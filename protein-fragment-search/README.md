# Protein Fragment Search 1.1.2

Search a local protein sequence database for matching regions and compare the
full query with a selected hit. Search and comparison run locally.

## Set up and run

On the repository page, select **Code → Download ZIP**, extract the download,
and open the `protein-fragment-search` folder. It contains `protein_search.pyw`
and the bundled database, `ss_clean.zip`. Keep both files together, then install
the Python dependencies and run the script from that folder.

```powershell
python -m pip install numpy numba biopython PySide6
python protein_search.pyw
```

The utility was tested with Python 3.13 on Windows.

## Choose a database

The bundled `ss_clean.zip` contains 162,724 PDB chain records with secondary
structure annotations. On the first search, the utility extracts `ss_clean.txt`
beside the ZIP. Later searches use the extracted file. If `ss_clean.txt` is
already present, the utility uses it directly.

You can also click **Browse** and select a protein FASTA file or a ZIP containing
one `.txt`, `.fasta`, `.fa`, or `.faa` database. The extracted file uses the ZIP's
base name and the database's extension, and goes in the same directory as the ZIP.
To use a different snapshot alongside an older one, give the new ZIP a different
base name and select it with **Browse**. For a small example, download the
[1CRN FASTA](https://www.rcsb.org/fasta/entry/1CRN/download). To build a database
of entries you want to search, use the
[RCSB PDB FASTA download tool](https://www.rcsb.org/downloads/fasta) and choose
**Single FASTA File**.

Files with paired `>PDB:chain:sequence` and `>PDB:chain:secstr` records also
show the secondary structure alongside the alignment. The `:secstr` block
should immediately follow its sequence block. Keep the spaces in the secondary
structure lines to preserve their positions. PDB archive data are available
under the [wwPDB data usage policy](https://www.wwpdb.org/about/usage-policies).

## Search and compare

1. Paste one sequence in one-letter amino acid codes or as a single FASTA record.
   The query can be up to 5,000 residues. Spaces, residue numbers, and case are
   ignored.
2. Choose a search mode and click **Find matches**.
   - **Exact matches only** finds the longest continuous exact match in each
     record and ranks hits by match length.
   - **Allow substitutions and gaps** selects candidates by exact blocks and
     short shared fragments, then scores them with local alignment. Scores are
     +2 for a match, −2 for a substitution, −4 to open a gap, and −1 to extend it.
     Identity is the percentage of all alignment columns with exact matches.
     Candidate selection can miss weak matches. Increasing **Candidates** takes
     longer and may recover more hits.
3. Select a hit to inspect its alignment or use **Save CSV** to export the results.
   **Compare full sequences** aligns the selected record against the query from
   the last search. It offers overlap, local, and global alignment with BLOSUM62
   or BLOSUM45 and adjustable gap penalties. You can save that report as text.

The search returns one best region per database record. Positions start at 1
and both endpoints are included. **Exact block** reports the longest exact
match anywhere in the record. **Save CSV** exports the displayed hits and their
alignments in search order as UTF-8 with semicolon separators.

## Full sequence comparison

- **Overlap (free end gaps)** compares both sequences and leaves unmatched
  terminal tails unpenalized.
- **Local** finds the best matching region.
- **Global** compares the sequences end to end and penalizes terminal gaps.

The default is BLOSUM62 with gap opening and extension penalties of 10 and
0.5. **Lower gap penalties** reduces the opening penalty to 6. Click
**Recalculate** after changing the settings.

The report includes coverage of both sequences, exact matches, substitutions,
gaps, and similar substitutions with a positive matrix score. Coverage is
measured between the first and last columns that have residues on both sides.
The alignment marks exact matches with `|`, similar substitutions with `+`,
other substitutions with `.`, and gaps with `-`. Pair comparison scores use
different scoring rules from database search scores.

The database stays in memory until the selected file changes. The first search
also compiles the search routine with Numba. Searches and pair comparisons run
in the background.

## Screenshot

![Protein Fragment Search showing a result table and a selected alignment](protein_search.jpg)
