# Simple all-rounder 6-frame ORF finder
A simple, CLI-based Python tool for identifying **Open Reading Frames (ORFs)** across all six reading frames of a DNA sequence. This tool is designed to handle alternative start codons and reverse-strand coordinate mapping.
## Features
* **6-Frame Analysis**: Scans three forward and three reverse-complement frames.
* **Global Coordinat Mapping**: Reverse strand ORFs are automatically mapped to the original 5' $\rightarrow$ 3' forward strand coordinates.
* **NCBI Genetic Code Support**: Integrated with `Bio.Data.CodonTable` to support all 30+ official genetic tables such as Standard, Bacterial, Mitochondrial, etc.
* **Alternative Start Handling**: Identifies `GTG` or `TTG` as start codons and translates them to Methionine (`M`) at the intial protein position while maintaining their standard translation elsewhere.
* **Strict Mode**: Optional toggle to limit searches to the standard `ATG` start codon.
## Installation
This tool requires Python 3.x and the Biopython library.
```
pip install biopython
```
## Usage
Run the tool from your terminal using the following arguments:
```
python <file-name> -i <path-to-fasta> -m <minimum-orf-length> -t <table-id>
```
For example:
```
python src/finder.py -i data/example.fasta -m 90 -t 11
```
## How it works
### The Coordinate System
* Forward Strand (+): Coordinates are 1 to L.
* Reverse Strand (-): Coordinates are mapped to the forward string, so that Start < End
### Translation Logic
This tool follows the biological standard where the first amino acid of an ORF is translated as Methionine (`M`), even if the start codon is an alternative like `TTG` or `GTG`. This behavior can be disabled using the `--strict` argument, which ensures only `ATG` is the only start codon.
## License
This project is open-source and available under the MIT License.