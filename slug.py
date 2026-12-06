import argparse
import sys


class ProteinParam:
    aa2mw = {
        'A': 89.093,
        'G': 75.067,
        'M': 149.211,
        'S': 105.093,
        'C': 121.158,
        'H': 155.155,
        'N': 132.118,
        'T': 119.119,
        'D': 133.103,
        'I': 131.173,
        'P': 115.131,
        'V': 117.146,
        'E': 147.129,
        'K': 146.188,
        'Q': 146.145,
        'W': 204.225,
        'F': 165.189,
        'L': 131.173,
        'R': 174.201,
        'Y': 181.189,
    }

    mwH2O = 18.015
    aa2abs280 = {'Y': 1490, 'W': 5500, 'C': 125}

    aa2chargePos = {'K': 10.5, 'R': 12.4, 'H': 6}
    aa2chargeNeg = {'D': 3.86, 'E': 4.25, 'C': 8.33, 'Y': 10}
    aaNterm = 9.69
    aaCterm = 2.34

    def __init__(self, protein):
        """
        Initializes a ProteinParam instance by cleaning it up and counting the letters.
        """
        inClean = ''.join(protein.upper().split())
        self.aaCompositionDictionary = {aa: 0 for aa in 'ACDEFGHIKLMNPQRSTVWY'}

        for aa in inClean:
            if aa in self.aaCompositionDictionary:
                self.aaCompositionDictionary[aa] += 1

    def aaCount(self):
        """Counts the total number of valid amino acids we found."""
        return sum(self.aaCompositionDictionary.values())

    def pI(self, precision=2):
        """
        Finds the balance point (pI) where the net charge gets closest to 0.
        It uses binary search.
        """
        if self.aaCount() == 0:
            return 0.0

        low = 0.0
        high = 14.0
        tolerance = 10 ** -(precision + 2)

        while (high - low) > tolerance:
            middlepH = (high + low) / 2
            if self._charge_(middlepH) < 0:
                high = middlepH
            else:
                low = middlepH

        return round(middlepH, precision)

    def aaComposition(self):
        """Return the dictionary containing the amino acid counts."""
        return self.aaCompositionDictionary

    def _charge_(self, pH):
        """Calculates the overall positive or negative charge at a specific pH."""
        if self.aaCount() == 0:
            return 0.0

        posCharge = 10**ProteinParam.aaNterm / (
            10**ProteinParam.aaNterm + 10**pH
        )
        for aa, pKa in ProteinParam.aa2chargePos.items():
            count = self.aaCompositionDictionary[aa]
            posCharge += count * (10**pKa / (10**pKa + 10**pH))

        negCharge = 10**pH / (10**ProteinParam.aaCterm + 10**pH)
        for aa, pKa in ProteinParam.aa2chargeNeg.items():
            count = self.aaCompositionDictionary[aa]
            negCharge += count * (10**pH / (10**pKa + 10**pH))

        return posCharge - negCharge

    def molarExtinction(self, Cystine=True):
        """Measures how much light the protein absorbs at 280nm."""
        numY = self.aaCompositionDictionary.get('Y', 0)
        numW = self.aaCompositionDictionary.get('W', 0)
        numC = self.aaCompositionDictionary.get('C', 0)

        extY = ProteinParam.aa2abs280['Y'] * numY
        extW = ProteinParam.aa2abs280['W'] * numW
        extC = ProteinParam.aa2abs280['C'] * numC if Cystine else 0

        return float(extY + extW + extC)

    def massExtinction(self, Cystine=True):
        """Divides the light absorption score by the total molecular weight."""
        myMW = self.molecularWeight()
        return self.molarExtinction(Cystine=Cystine) / myMW if myMW else 0.0

    def molecularWeight(self):
        """Calculates how heavy the protein is."""
        totalAA = self.aaCount()
        if totalAA == 0:
            return 0.0

        mwSum = sum(
            count * (ProteinParam.aa2mw[aa] - ProteinParam.mwH2O)
            for aa, count in self.aaCompositionDictionary.items()
            if aa in ProteinParam.aa2mw
        )
        return ProteinParam.mwH2O + mwSum


class FastAreader:
    """Reads sequences from a FASTA file, ignoring '>' header lines."""

    def __init__(self, fname=''):
        self.fname = fname

    def doOpen(self):
        if self.fname in ('', '-'):
            return sys.stdin
        else:
            return open(self.fname)

    def readFasta(self):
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
    Uses Invertebrate Mitochondrial genetic code (Table 5) by default.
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

    invertebrate_mito_table = standard_table.copy()
    invertebrate_mito_table.update({
        'AGA': 'S',
        'AGG': 'S',
        'ATA': 'M',
        'TGA': 'W',
    })

    codon_table = invertebrate_mito_table if mito else standard_table
    seq = seq.replace('U', 'T')
    protein = []

    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        aa = codon_table.get(codon, '')
        if aa == '*':
            break
        protein.append(aa)

    return ''.join(protein)


def main():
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

    for header, seq in reader.readFasta():
        start_idx = max(0, args.start - 1)
        stop_idx = args.stop if args.stop is not None else len(seq)
        sub_seq = seq[start_idx:stop_idx]

        if args.reverse:
            sub_seq = reverse_complement(sub_seq)

        if sub_seq and set(sub_seq).issubset({'A', 'T', 'C', 'G', 'U', 'N'}):
            protein_seq = translate_dna(sub_seq, mito=not args.standard_code)
        else:
            protein_seq = sub_seq

        print(f'Header: {header}')
        strand_label = 'Reverse (-)' if args.reverse else 'Forward (+)'
        print(
            f'Nucleotide Region (1-based): {args.start} to {stop_idx} [{strand_label}]'
        )
        
        print(f'Translated Protein Length: {len(protein_seq)} aa')
        print(f'\n>{header}\n{protein_seq}\n')


        myParamMaker = ProteinParam(protein_seq)
        myAAnumber = myParamMaker.aaCount()

        print('Number of Amino Acids: {aaNum}'.format(aaNum=myAAnumber))
        '''
        print(
            'Molecular Weight: {:.1f}'.format(myParamMaker.molecularWeight())
        )
        print(
            'molar Extinction coefficient: {:.2f}'.format(
                myParamMaker.molarExtinction()
            )
        )
        print(
            'mass Extinction coefficient: {:.2f}'.format(
                myParamMaker.massExtinction()
            )
        )
        print('Theoretical pI: {:.2f}'.format(myParamMaker.pI()))
        '''
        print('Amino acid composition:')

        if myAAnumber == 0:
            myAAnumber = 1
        for aa, n in sorted(
            myParamMaker.aaComposition().items(), key=lambda item: item[0]
        ):
            print('\t{} = {:.2%}'.format(aa, n / myAAnumber))
        print('-' * 40)


if __name__ == '__main__':
    main()
