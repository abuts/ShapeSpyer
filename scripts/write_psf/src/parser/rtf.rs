use crate::Residue;
use std::collections::HashMap;
use std::fs::File;
use std::io;
use std::io::BufRead;
use std::path::Path;

pub fn parse_rtf(
    rtf_files: &[&str],
) -> io::Result<(HashMap<String, Residue>, HashMap<String, f32>)> {
    // TODO Could change HM to vec here?

    let mut residues = HashMap::new();
    let mut atom_masses = HashMap::new();
    let mut current_residue: Option<String> = None;

    for rtf_file in rtf_files {
        let path = Path::new(rtf_file);
        let file = File::open(path)?;
        let reader = io::BufReader::new(file);

        for line in reader.lines() {
            let line = line?;

            if line.starts_with("MASS") {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() >= 4 {
                    let atom_type = parts[2];
                    if let Ok(mass) = parts[3].parse::<f32>() {
                        atom_masses.insert(atom_type.to_string(), mass);
                    }
                }
            } else if line.starts_with("RESI") {
                let parts: Vec<&str> = line.split_whitespace().collect();
                current_residue = Some(parts[1].to_string());
                residues.insert(
                    current_residue.clone().unwrap(),
                    Residue {
                        atoms: Vec::new(),
                        bonds: Vec::new(),
                        impropers: Vec::new(),
                    },
                );
            } else if line.starts_with("ATOM") {
                if let Some(ref residue) = current_residue {
                    let parts: Vec<&str> = line.split_whitespace().collect();
                    let atom_name = parts[1].to_string();
                    let atom_type = parts[2].to_string();
                    let charge = parts[3].parse::<f32>().unwrap_or(0.0);
                    residues
                        .get_mut(residue)
                        .unwrap()
                        .atoms
                        .push((atom_name, atom_type, charge));
                }
            } else if line.starts_with("BOND") || line.starts_with("DOUBLE") {
                if let Some(ref residue) = current_residue {
                    let parts: Vec<&str> = line.split_whitespace().collect();
                    let bonds: Vec<(String, String)> = parts[1..]
                        .chunks(2)
                        .map(|chunk| (chunk[0].to_string(), chunk[1].to_string()))
                        .collect();
                    residues.get_mut(residue).unwrap().bonds.extend(bonds);
                }
            } else if line.starts_with("IMPR") {
                if let Some(ref residue) = current_residue {
                    let parts: Vec<&str> = line.split_whitespace().collect();
                    let impropers: Vec<(String, String, String, String)> = parts[1..]
                        .chunks(4)
                        .map(|chunk| {
                            (
                                chunk[0].to_string(),
                                chunk[1].to_string(),
                                chunk[2].to_string(),
                                chunk[3].to_string(),
                            )
                        })
                        .collect();
                    residues
                        .get_mut(residue)
                        .unwrap()
                        .impropers
                        .extend(impropers);
                }
            }
        }
    }

    Ok((residues, atom_masses))
}
