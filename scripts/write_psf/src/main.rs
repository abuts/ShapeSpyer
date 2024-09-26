mod parser;
mod writer;

use crate::parser::rtf::parse_rtf;
use clap::{command, Arg};
use serde_yaml::Value;
use std::env;
use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::time::Instant;
//use serde_yaml::Value::String;

#[derive(Debug)]
struct Atom {
    index: u32,
    name: String,
    resname: String,
    resid: u32,
    segment: String,
    x: f32,
    y: f32,
    z: f32,
    element: String,
}

#[derive(Debug)]
struct Residue {
    atoms: Vec<(String, String, f32)>,
    bonds: Vec<(String, String)>,
    impropers: Vec<(String, String, String, String)>,
}

fn load_yaml(yaml_path: &Path) -> Result<Value, Box<dyn std::error::Error>> {
    let file = File::open(yaml_path)?;
    let reader = BufReader::new(file);
    let yaml_data: Value =
        serde_yaml::from_reader(reader).map_err(|e| format!("Failed to parse YAML: {}", e))?;
    Ok(yaml_data)
}

fn find_file(paths: &[PathBuf]) -> Option<PathBuf> {
    for path in paths {
        println!("Searching for file at: {}", path.display());
        if path.exists() {
            return Some(path.to_path_buf());
        }
    }
    None
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let match_result = command!()
        .about("This app is a work in progress- Made by Saul Beck STFC :: Example Usage --rtf top_all36_lipid.rtf top_all36_water_ions.rtf --in ionized.pdb --out ionized.psf")
        .arg(
            Arg::new("input")
                .short('i')
                .long("input")
                .aliases(["in", "inp"])
                .help("PDB file whose topology is needed (either the file name or the path)"),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .aliases(["out"])
                .help("Output topology PSF file (either the file name or the path)")
                .required(true),
        )
        .arg(
            Arg::new("yaml")
                .short('y')
                .long("yaml")
                .help("YAML file from previous run"),
        )
        .arg(
            Arg::new("rtf")
                .short('r')
                .long("rtf")
                .num_args(1..)
                .help("RTF files to parse (can specify multiple) Example : --rtf top_all36_lipid.rtf top_all36_water_ions.rtf")
        )
        .arg(
            Arg::new("directory")
                .short('d')
                .long("dir")
                .help("Directory to search for files")
        )
        .get_matches();

    let dir_path = match match_result.get_one::<String>("directory") {
        Some(dir) => PathBuf::from(dir),
        None => env::current_dir()?,  // Fallback to the current working directory
    };

    if !dir_path.is_dir() {
        eprintln!("Error: '{}' is not a valid directory.", dir_path.display());
        return Err("Invalid directory".into());
    }

    println!("Using the directory to search for files: {} (HINT: You can change this with the dir argument)", dir_path.display());

    // First, check if input flag is given
    let input_file = if let Some(input) = match_result.get_one::<String>("input") {
        println!("Using input file specified by --input flag: {}", input);
        input.to_string()
    } else {
        println!("No input argument was given. Looking for YAML file...");

        // If no input flag, check for YAML file
        let yaml_file = if let Some(yaml) = match_result.get_one::<String>("yaml") {
            PathBuf::from(yaml)
        } else {
            PathBuf::from("input-dump.yaml")
        };
        match load_yaml(&yaml_file) {
            Ok(data) => {
                println!("YAML data loaded successfully");
                match data["output"]["file"].as_str() {
                    Some(file) => {
                        println!("Found input file in YAML: {}", file);
                        file.to_string()
                    }
                    None => {
                        return Err("YAML file found but could not find input file information".into());
                    }
                }
            }
            Err(e) => {
                eprintln!("Error: No input file specified and YAML file not found or invalid.");
                eprintln!("Please specify an input file using the --input flag or provide a valid YAML file.");
                eprintln!("Example usage: --input ionized.pdb");
                eprintln!("YAML error: {}", e);
                return Err("No input file specified".into());
            }
        }
    };

    let output_file = match_result.get_one::<String>("output").unwrap();

    // RTF files are always taken from command line arguments
    let rtf_files: Vec<String> = match_result.get_many::<String>("rtf")
        .map(|values| values.map(String::from).collect())
        .unwrap_or_default();

    let input_path = if Path::new(&input_file).is_absolute() {
        PathBuf::from(input_file)
    } else {
        dir_path.join(input_file)
    };

    if !input_path.exists() {
        return Err(format!("Input file not found: {}. Please check if the file exists and the path is correct.", input_path.display()).into());
    }

    let output_path = if Path::new(output_file).is_absolute() {
        PathBuf::from(output_file)
    } else {
        dir_path.join(output_file)
    };

    println!("Using input PDB file: {}", input_path.display());
    println!(
        "Using output PSF file: {}. Warning: This file will be overwritten if it already contains data.",
        output_path.display()
    );


    if rtf_files.is_empty() {
        println!("WARNING: No RTF files provided. Proceeding without parsing any RTF files.");
    } else {
        let rtf_paths: Vec<PathBuf> = rtf_files.iter()
            .map(|file| {
                let path = PathBuf::from(file);
                if path.is_absolute() {
                    path
                } else {
                    dir_path.join(file)
                }
            })
            .collect();

        println!("RTF files to parse:");
        for rtf_path in &rtf_paths {
            if rtf_path.exists() {
                println!("  {}", rtf_path.display());
            } else {
                eprintln!("  WARNING: RTF file not found: {}", rtf_path.display());
            }
        }
    }

    let time_to_parse_pdb = Instant::now();
    let atoms = parser::pdb::parse_pdb(input_path.to_str().ok_or("Invalid PDB file path")?)?;
    println!("Elapsed time to parse PDB: {:.2?}", time_to_parse_pdb.elapsed());

    println!("Parsing RTF files: {:?}", rtf_files);
    let time_to_parse_rtf = Instant::now();
    let rtf_file_paths: Vec<&str> = rtf_files.iter().map(|s| s.as_str()).collect();
    let (residues, atom_masses) = parse_rtf(&rtf_file_paths).unwrap_or_default();
    println!("Elapsed time to parse RTF: {:.2?}", time_to_parse_rtf.elapsed());

    let psf_file = dir_path.join(output_file);
    println!("Writing PSF file: {}", psf_file.display());
    let time_to_write_psf = Instant::now();
    writer::psf::write_psf(
        psf_file.to_str().ok_or("Invalid PSF file path")?,
        &atoms,
        &residues,
        &atom_masses,
    )?;
    println!("PSF file written successfully.");
    println!("Elapsed time to write PSF: {:.2?}", time_to_write_psf.elapsed());

    Ok(())
}