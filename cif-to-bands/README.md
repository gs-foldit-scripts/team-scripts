# Foldit CIF to Bands in Space

Use a reference protein structure to place Bands in Space (BiS) in a Foldit
puzzle. The bands give Foldit target positions for selected atoms from the
reference structure. The recipe can also export bands from one Foldit puzzle
and restore them in another.

## Requirements

- Python 3 with Biopython (`python -m pip install biopython`). The graphical
  converter also needs Tkinter.
- Foldit with support for Lua recipes and Bands in Space.

## Convert a structure and import it into Foldit

1. After downloading or cloning the repository, open the `cif-to-bands/` folder.
2. Run `python prepare_cif_band_data.pyw` from that folder. Set **Output mode**
   to **BiS conformation bands**.
3. Enter an RCSB PDB ID or URL, or browse to a local mmCIF or PDB file. Choose
   the model number and click **Load**. If you use several chains, arrange them
   in the same order as the chains in the Foldit puzzle.
4. Click **Generate and copy**. The converter copies the band data to the
   clipboard and saves a text file in `generated/`.
5. Open the target puzzle and run `transfer_conformation_bis.lua` as a Foldit
   recipe. Paste the text into **Bands data** and click **Restore**.
6. Run Foldit's optimization tools, such as Wiggle, to move the structure toward
   the saved positions.

The default **FBS2 coordinate data** output is for separate Foldit recipes such
as PDB Conformer GAB and PDB Conformer Band Search. Use **BiS conformation bands**
with the recipe in this bundle.

## Sidechain bands

The Python GUI exports all available C-alpha positions. By default, it also
exports the sidechains that have coordinates for at least four heavy atoms.
**Sidechains to export (%)** sets the percentage of residues with an available
sidechain to include. The converter starts with the largest sidechains and
saves all available heavy atoms for each included sidechain.

After C-alpha alignment, **Restore** ranks the saved sidechains by how far
their atoms are from their saved positions. The defaults are to apply bands
to the 30% with the largest deviations and to create at most one band per
sidechain. Adjust **Restore worst sidechains %** and **Max bands per sidechain**
to change those limits. Enable **Don't band selected atoms** to skip selected
residues when placing bands.

The Python converter now writes BiS v2 data. The bundled Lua recipe accepts
both v1 and v2.

## Command-line conversion

Convert chain A from the first model of a local mmCIF file. Add `--force` if you
intend to replace an existing output file.

```text
python structure_to_bis.py model.cif --chain A --output bands.txt
```

For multiple chains, pass `--chains A,B` in Foldit sequence order. Run
`python structure_to_bis.py --help` to see all options.

## Sequence matching and placement

The recipe aligns the full reference and target protein sequences. It requires
at least three exact matches and an identity of at least 80%, calculated as the
number of exact matches divided by the length of the longer sequence. It places
bands only on exact matches and skips residues with no target counterpart.

The recipe automatically chooses C-alpha atoms to position the bands. To place
the bands relative to a region you trust, select that region in Foldit and enable
**Restore: align to selected C-alpha**. This needs at least three non-collinear
selected C-alpha atoms that have matching coordinates in the band data. The
selection controls placement of the entire set of bands. The recipe log reports
the sequence match and the positional error at the anchor atoms.
