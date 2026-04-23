# molclassify

A command-line tool written in Go that classifies molecules from **MOL V2000** format files into biochemical categories such as carbohydrates, nucleotides, amino acids, lipids, and more.

## Features

- Parses standard **MOL V2000** files (`.mol`)
- Classifies into: Carbohydrate, Nucleobase, Nucleoside, Nucleotide, Amino Acid, Lipid, Peptide, Steroid, Porphyrin, Coenzyme/Cofactor, Aromatic Compound, Inorganic, and more
- Provides a **subclass** for finer-grained identification (e.g. *Pyranose monosaccharide*, *Fatty Acid*, *Purine base*)
- Handles **implicit hydrogen** inference from valence rules when H atoms are absent
- Optional **RCSB PDB lookup** (`--rcsb`) fetches the official compound name, type, and formula from the [RCSB Chemical Component Dictionary](https://www.rcsb.org/docs/general-help/chemical-component-dictionary)
- Reads from **stdin** (`-`) or a file path
- `--verbose` shows the reasoning behind each classification

## Classification Logic

The classifier works entirely from the molecular graph — no external dependencies or cheminformatics libraries required. It uses:

| Signal | Used for |
|---|---|
| Empirical formula (CH₂O)ₙ | Carbohydrate detection |
| O-containing 5/6-membered rings | Distinguishing sugar rings from aromatic rings |
| N-containing fused bicyclic rings | Purine/pyrimidine base detection |
| –NH₂ + –COOH groups | Amino acid detection |
| Long carbon chain + –COOH | Fatty acid / lipid detection |
| Amide bonds (–CO–NH–) | Peptide backbone detection |
| 3× six-ring + 1× five-ring fused | Steroid skeleton |
| 4× pyrrole rings + metal | Porphyrin / heme |
| Multiple phosphates + adenine-like N | Coenzyme (NAD, FAD, CoA, etc.) |

## Build

```bash
git clone <this-repo>
cd molclassify
go build -o molclassify .
```

Requires Go 1.18+. No external dependencies.

## Usage

```
Usage: molclassify [OPTIONS] <file.mol>

Classify a molecule in MOL V2000 format.

Options:
  --rcsb      Query RCSB PDB for additional identification
  --verbose   Show full reasoning
  --help      Show this help

If <file.mol> is '-', read from stdin.
```

## Examples

```bash
# Basic classification
./molclassify glucose.mol

# With subclass reasoning shown
./molclassify --verbose glucose.mol

# With RCSB PDB lookup for official name and type
./molclassify --rcsb --verbose atp.mol

# Read from stdin
cat molecule.mol | ./molclassify -
```

### Example output — Glucose

```
═══════════════════════════════════════════════
  Molecule: Glucose
  Formula:  C6H12O6
  Atoms: 12  Bonds: 12
───────────────────────────────────────────────
  Class:      Carbohydrate
  Subclass:   Pyranose monosaccharide (6-membered ring)
  Confidence: High
  Reasoning:
    • Formula ≈ (CH2O)n: C=6 H=12(est) O=6, O/C=1.00
═══════════════════════════════════════════════
```

### Example output — Glycine (with RCSB)

```
═══════════════════════════════════════════════
  Molecule: Glycine
  Formula:  C2H5NO2
  Atoms: 5  Bonds: 4
───────────────────────────────────────────────
  Class:      Amino Acid
  Subclass:   Aliphatic (Ala/Val/Leu/Ile/Gly)
  Confidence: High
───────────────────────────────────────────────
  RCSB PDB lookup... match found!
  CCD ID:       GLY
  RCSB Name:    GLYCINE
  RCSB Type:    L-peptide linking
  RCSB Formula: C2 H5 N O2
  InChI Key:    DHMQDGOQFOQNFH-UHFFFAOYSA-N
  RCSB Page:    https://www.rcsb.org/ligand/GLY
═══════════════════════════════════════════════
```

## RCSB PDB Integration

When `--rcsb` is passed, the tool:

1. Computes the molecule's Hill-order empirical formula (with estimated implicit H if not present in the file)
2. Looks the formula up in a built-in map of ~40 common biochemical compounds
3. Fetches the full Chemical Component record from `https://data.rcsb.org/rest/v1/core/chemcomp/<CCD_ID>`
4. Displays the official RCSB name, type, InChI Key, and a direct link to the RCSB ligand page

For molecules not in the built-in map, no network call is made. You can extend `commonFormulaMap` in `main.go` with additional CCD IDs from [RCSB's ligand search](https://www.rcsb.org/search?request=%7B%22query%22%3A%7B%22type%22%3A%22terminal%22%2C%22service%22%3A%22text%22%7D%2C%22return_type%22%3A%22mol_definition%22%7D).

## Supported Classification Classes

| Class | Examples |
|---|---|
| Carbohydrate | Glucose, Ribose, Sucrose |
| Nucleobase | Adenine, Guanine, Cytosine, Uracil |
| Nucleoside | Adenosine, Guanosine |
| Nucleotide | AMP, ADP, ATP, GTP |
| Amino Acid | Glycine, Alanine, Phenylalanine |
| Peptide | Di/tripeptides, polypeptide fragments |
| Lipid | Fatty acids, phospholipids, waxes |
| Steroid | Cholesterol, steroid hormones |
| Porphyrin | Heme, chlorophyll (metal-bound) |
| Coenzyme/Cofactor | NAD⁺, FAD, Coenzyme A |
| Aromatic Compound | Benzene, phenol, benzoic acid, PAHs |
| Heterocyclic Aromatic | Pyridine, pyrimidine derivatives |
| Inorganic | Ions, metal complexes, salts |
| Unknown Organic | Fallback with diagnostic info |

## Limitations

- Ring detection uses DFS and may over-count rings in highly fused systems
- Implicit H estimation uses simple valence rules; charged atoms or exotic valences may throw off the count
- The RCSB built-in map covers ~40 common compounds; extend `commonFormulaMap` for others
- Stereochemistry (D/L, α/β anomers) is not currently resolved
