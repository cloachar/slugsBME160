"""
The FASTA Sequence Translator and Amino Acid Composition Analyzer.

This code reads DNA, RNA, or protein sequences from a FASTA file
translates nucleotide sequences into proteins, and calculates amino acid 
composition.
"""

import argparse
import sys

class ProteinParam:
    """Calculates basic physical and compositional parameters of a protein sequence."""

    def __init__(self, protein):
        """Initializes a ProteinParam instance by cleaning it up and counting the letters."""
        inClean = ''.join(protein.upper().split())
        self.aaCompositionDictionary = {aa: 0 for aa in 'ACDEFGHIKLMNPQRSTVWY'}

        for aa in inClean:
            if aa in self.aaCompositionDictionary:
                self.aaCompositionDictionary[aa] += 1

    def aaCount(self):
        """Counts the total number of valid amino acids we found."""
        return sum(self.aaCompositionDictionary.values())


    def aaComposition(self):
        """Return the dictionary containing the amino acid counts."""
        return self.aaCompositionDictionary


class FastAreader:
    """Parses sequences from FASTA-formatted files or standard input."""

    def __init__(self, fname=''):
        self.fname = fname

    def doOpen(self):
        """Opens the FASTA file or standard input for reading."""
        if self.fname in ('', '-'):
            return sys.stdin
        else:
            return open(self.fname)

    def readFasta(self):
        """Reads and yields FASTA sequences as (header, sequence) tuples."""
        header = ''
        sequence = ''
        with self.doOpen() as fileH:
            for line in fileH:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header:
                        yield header, sequence
                    header = line[1:].strip()
                    sequence = ''
                else:
                    sequence += ''.join(line.split()).upper()
        if header:
            yield header, sequence


def reverse_complement(seq):
    """Returns the reverse complement of a DNA/RNA sequence."""
    complement = str.maketrans('ATCGUN', 'TAGCAN')
    return seq.translate(complement)[::-1]


def translate_dna(seq, mito=True):
    """
    Translates a DNA/RNA sequence into an amino acid sequence.
    Uses Invertebrate Mitochondrial genetic code for slugs by default.
    """
    standard_table = {
        'TTT': 'F',
        'TTC': 'F',
        'TTA': 'L',
        'TTG': 'L',
        'CTT': 'L',
        'CTC': 'L',
        'CTA': 'L',
        'CTG': 'L',
        'ATT': 'I',
        'ATC': 'I',
        'ATA': 'I',
        'ATG': 'M',
        'GTT': 'V',
        'GTC': 'V',
        'GTA': 'V',
        'GTG': 'V',
        'TCT': 'S',
        'TCC': 'S',
        'TCA': 'S',
        'TCG': 'S',
        'CCT': 'P',
        'CCC': 'P',
        'CCA': 'P',
        'CCG': 'P',
        'ACT': 'T',
        'ACC': 'T',
        'ACA': 'T',
        'ACG': 'T',
        'GCT': 'A',
        'GCC': 'A',
        'GCA': 'A',
        'GCG': 'A',
        'TAT': 'Y',
        'TAC': 'Y',
        'TAA': '*',
        'TAG': '*',
        'CAT': 'H',
        'CAC': 'H',
        'CAA': 'Q',
        'CAG': 'Q',
        'AAT': 'N',
        'AAC': 'N',
        'AAA': 'K',
        'AAG': 'K',
        'GAT': 'D',
        'GAC': 'D',
        'GAA': 'E',
        'GAG': 'E',
        'TGT': 'C',
        'TGC': 'C',
        'TGA': '*',
        'TGG': 'W',
        'CGT': 'R',
        'CGC': 'R',
        'CGA': 'R',
        'CGG': 'R',
        'AGT': 'S',
        'AGC': 'S',
        'AGA': 'R',
        'AGG': 'R',
        'GGT': 'G',
        'GGC': 'G',
        'GGA': 'G',
        'GGG': 'G',
    }

    # NCBI Translation of Invertebrate Mitochondrial genetic code overrides
    invertebrate_mito_table = standard_table.copy()
    invertebrate_mito_table.update({
        'AGA': 'S',
        'AGG': 'S',
        'ATA': 'M',
        'TGA': 'W',
    })

    codon_table = invertebrate_mito_table if mito else standard_table
    # Normalize RNA uracil ('U') to thymine ('T') for codon lookup
    seq = seq.replace('U', 'T')
    protein = []

    # Step through the sequence in non-overlapping triplet codons.
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        aa = codon_table.get(codon, '')
        if aa == '*':
            break
        protein.append(aa)

    return ''.join(protein)


def main():
    """Parses CLI arguments and executes sequence extraction, translation, and reporting."""

    parser = argparse.ArgumentParser(
        description='Calculate protein parameters from a FASTA sequence.'
    )
    parser.add_argument('fasta', help='Input FASTA file path')
    parser.add_argument(
        '--start',
        type=int,
        default=1,
        help='1-based start position of the gene (excluding header, default: 1)',
    )
    parser.add_argument(
        '--stop',
        type=int,
        default=None,
        help='1-based inclusive stop position of the gene (excluding header, default: end of sequence)',
    )
    parser.add_argument(
        '--reverse',
        action='store_true',
        help='Take the reverse complement of the sliced region (for minus-strand genes)',
    )
    parser.add_argument(
        '--standard-code',
        action='store_true',
        help='Use standard nuclear genetic code instead of invertebrate mitochondrial code',
    )
    args = parser.parse_args()

    reader = FastAreader(args.fasta)

    # ------------------------------------------------------------------#
    for header, seq in reader.readFasta():
        # Convert 1-based inclusive coordinates into 0-based Python slice indices.
        start_idx = max(0, args.start - 1)
        stop_idx = args.stop if args.stop is not None else len(seq)
        sub_seq = seq[start_idx:stop_idx]

        # Orient minus-strand features into 5'->3' coding direction before translation
        if args.reverse:
            sub_seq = reverse_complement(sub_seq)

        if sub_seq and set(sub_seq).issubset({'A', 'T', 'C', 'G', 'U', 'N'}):
            protein_seq = translate_dna(sub_seq, mito=not args.standard_code)
        else:
            protein_seq = sub_seq

        # ------------------------------------------------------------------#
        # Print the translated protein sequence and its properties
        print(f'Header: {header}')
        strand_label = 'Reverse (-)' if args.reverse else 'Forward (+)'
        print(
            f'Nucleotide Region (1-based): {args.start} to {stop_idx} [{strand_label}]'
        )
        
        print(f'Translated Protein Length: {len(protein_seq)} aa')
        print(f'\n>{header}\n{protein_seq}\n')

        # Compute and display amino acid counts and relative percentages.
        myParamMaker = ProteinParam(protein_seq)
        myAAnumber = myParamMaker.aaCount()

        print('Number of Amino Acids: {aaNum}'.format(aaNum=myAAnumber))
    
        print('Amino acid composition:')

        # Prevent ZeroDivisionError.
        if myAAnumber == 0:
            myAAnumber = 1
        for aa, n in sorted(
            myParamMaker.aaComposition().items(), key=lambda item: item[0]
        ):
            print('\t{} = {:.2%}'.format(aa, n / myAAnumber))
        print('-' * 40)


if __name__ == '__main__':
    main()
