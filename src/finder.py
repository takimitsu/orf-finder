from Bio.Data import CodonTable
import argparse

def fasta_reader(pathname: str):
    header = None
    sequence = []

    for line in pathname:
        line = line.strip()
        if not line: continue

        if line.startswith(">"):
            if header:
                yield header, "".join(sequence)

            header = line[1:]
            sequence = []
        else:
            sequence.append(line)

    if header:
        yield header, "".join(sequence)

def reverse_complement(sequence: str) -> str:
    trans_table = str.maketrans("ATGC", "TACG")

    return sequence.translate(trans_table)[::-1]

def translate_sequence(sequence: str, table_id: int = 1) -> str:
    table = CodonTable.ambiguous_dna_by_id[table_id]

    protein = []

    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i+3].upper()

        if codon in table.stop_codons:
            protein.append("*")
        elif i == 0:
            protein.append("M")
        else:
            aa = table.forward_table.get(codon, "X")

            protein.append(aa)

    return "".join(protein)

def find_orfs_in_frame(sequence: str, min_len: int = 0, table_id: int = 1) -> list:
    """
    Scans a DNA sequence to find Open Reading Frames (ORFs) in the 3 forward (+) and 3 reverse (-) strands.

    Args:
        sequence (str): The DNA sequence to scan.
        min_len (int): Minimum length of the ORF (in nucleotides) to be kept.
        start_codons (list): List of valid start codons, defaults to the human start codon.
        stop_codons (list): List of valid stop codons, defaults to the human stop codons. 
    
    Returns:
        list: A list of dictionaries containing ORF data. The data is as follows: {'start': int, 'end': int, 'strand': str, 'frame': int, 'length': int, 'sequence': str}
    """
    table = CodonTable.ambiguous_dna_by_id[table_id]
    start_codons = table.start_codons
    stop_codons = table.stop_codons

    result = []
    sequence = sequence.upper()

    for frame in range(3):
        start = None

        for i in range(frame, len(sequence) - 2, 3):
            codon = sequence[i:i+3]

            if start is None and codon in start_codons:
                start = i
            elif start is not None and codon in stop_codons:
                end = i + 3
                orf_seq = sequence[start:end]

                if len(orf_seq) >= min_len:
                    result.append({"start": start + 1, "end": end, "frame": frame + 1, "strand": "+", "length": len(orf_seq), "sequence": orf_seq, "protein": translate_sequence(orf_seq)})

                start = None

    return result

def find_all_orfs(sequence: str, min_len: int = 0, table_id: int = 1) -> list:
    all_orfs = []

    forward_orfs = find_orfs_in_frame(sequence, min_len, table_id)
    all_orfs.extend(forward_orfs)

    rc_sequence = reverse_complement(sequence)
    reverse_orfs = find_orfs_in_frame(rc_sequence, min_len, table_id)

    seq_len = len(sequence)
    
    for orf in reverse_orfs:
        original_start = seq_len - orf["end"] + 1
        original_end = seq_len - orf["start"] + 1

        orf["start"] = original_start
        orf["end"] = original_end
        orf["strand"] = "-"

        all_orfs.append(orf)

    return all_orfs

def main():
    parser = argparse.ArgumentParser(description="6-frame ORF finder")
    parser.add_argument("-i", "--input", required=True, help="Path to the input FASTA file")
    parser.add_argument("-m", "--min-len", type=int, default=3, help="Minimum ORF length (nt)")
    parser.add_argument("-t", "--table", type=int, default=1, help="NCBI Genetic Code table")

    args = parser.parse_args()

    try:
        with open(args.input, "r") as fasta_file:
            for header, sequence in fasta_reader(fasta_file):
                print(f"\n# Sequence: {header}")
                print(f"# Length: {len(sequence)} bp")
                print("-" * 30)

                orfs = find_all_orfs(sequence, args.min_len, args.table)

                for orf in orfs:
                    print(f"[{orf['strand']}] Frame {orf['frame']}: {orf['start']}-{orf['end']} | "
                          f"Len: {orf['length']} | Protein: {orf['protein'][:30]}...")
    except FileNotFoundError:
        print(f"Error: The file '{args.input}' was not found.")
    except Exception as e:
        print(f"Error: {e}")

if __name__ == "__main__":
    main()