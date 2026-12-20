# ZBTB7A Protein Sequence Analysis

A small Python tool that downloads a protein sequence from UniProt, then reports
its length, molecular weight, hydropathy (GRAVY), amino acid composition and
C2H2 zinc-finger motifs. Built as a revisit of my MSc research on the ZBTB7A
transcription factor (sequence-based function prediction, Pondicherry University).

## Run it

```bash
pip install -r requirements.txt
python analyze_protein.py                 # human ZBTB7A, UniProt O95365
python analyze_protein.py --accession <UniProt ID>   # any other UniProt accession
python analyze_protein.py --fasta my.fa        # or a local FASTA file
```

Outputs: `results.md` (summary tables) and `composition.png` (bar chart).

## What it does

1. Fetches a FASTA record from the UniProt REST API (or reads a local file).
2. Computes length, molecular weight and GRAVY (Kyte-Doolittle scale).
3. Scans for C2H2 zinc fingers with the pattern `C-x(2-4)-C-x(12)-H-x(3-5)-H`.
4. Writes a Markdown report and an amino acid composition plot.

## Skills shown

Python, UniProt REST API, regular expressions for motif detection, command-line
tools (argparse), Markdown reporting, protein sequence analysis.

## Results

(Paste your own results here after running it: number of zinc fingers found,
their positions, and one sentence on what they suggest about DNA binding.)

## Next steps

- Cross-check the motifs against the UniProt/InterPro zinc-finger annotations.
- Compare ZBTB7A with related ZBTB family members.
- Add Biopython for pI and instability index.
