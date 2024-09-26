use crate::Atom;
use std::fs::File;
use std::io::{self, BufRead};
use std::path::Path;
pub fn parse_pdb(pdb_file: &str) -> io::Result<Vec<Atom>> {
    let path = Path::new(pdb_file);
    let file = File::open(path)?;
    let reader = io::BufReader::new(file);
    let mut atoms = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with("ATOM") || line.starts_with("HETATM") {
            let atom = Atom {
                index: line
                    .get(6..11)
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or_default(),
                name: line.get(12..16).unwrap_or("").trim().to_string(),
                resname: line.get(17..21).unwrap_or("").trim().to_string(),
                resid: line
                    .get(22..26)
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or_default(),
                segment: line.get(71..74).unwrap_or("").trim().to_string(),
                x: line
                    .get(30..38)
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or_default(),
                y: line
                    .get(38..46)
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or_default(),
                z: line
                    .get(46..54)
                    .and_then(|s| s.trim().parse().ok())
                    .unwrap_or_default(),
                element: line
                    .get(76..78)
                    .unwrap_or("ERROR -  ELEMENT")
                    .trim()
                    .to_string(),
            };

            atoms.push(atom);
        }
    }

    Ok(atoms)
}
