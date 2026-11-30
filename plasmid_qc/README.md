# Plasmid QC

Local Python MVP for Sanger sequencing QC against plasmid references. It can align one sequencing read to one specified plasmid reference, or search a folder of local plasmids to choose the best reference automatically. It detects mismatches and indels in the aligned region, annotates feature/CDS overlap, estimates coding consequences, and writes local HTML and JSON reports.

This is an MVP, not a full SnapGene replacement.

## Supported Inputs

Reference files and plasmid libraries:

- GenBank: `.gb`, `.gbk`
- FASTA: `.fa`, `.fasta`, `.fna`
- SnapGene `.dna`: attempted through Biopython when available; otherwise the tool fails with a clear message and asks you to export GenBank
- Library mode accepts a folder containing any mix of the supported reference formats

Sequencing files:

- AB1: `.ab1`, `.abi` through Biopython, including Phred quality when available
- FASTQ: `.fastq`, `.fq`
- FASTA: `.fa`, `.fasta`
- Plain sequence text: `.seq`

## Installation

On Windows PowerShell:

```powershell
cd plasmid_qc
python -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python -m pytest -q
python -m plasmid_qc.cli --check-install
```

Biopython is a required runtime dependency for real GenBank/FASTA/FASTQ parsing and for AB1/SnapGene support. BLAST+ is optional and is not required for the MVP.

## Using the desktop app

The desktop app is a thin PySide6/Qt layer around the same tested backend used by the CLI. Install the core and GUI dependencies from PowerShell:

```powershell
cd plasmid_qc
python -m pip install -r requirements.txt
python -m pip install -r requirements-gui.txt
```

Launch from the workspace root:

```powershell
# Run from the repository root
python plasmid_qc_gui.py
```

Or launch as a module:

```powershell
# Run from the repository root
python -m plasmid_qc.gui_app
```

Desktop workflow:

- Choose a plasmid library folder containing `.gb`, `.gbk`, `.dna`, `.fa`, or `.fasta` files. The app scans the folder and shows supported files plus skipped files.
- Add one or more sequencing reads with **Add sequencing files**, or add a whole reads folder. Supported read types are `.ab1`, `.seq`, `.fa`, `.fasta`, and `.fastq`.
- Choose an output folder, set minimum Phred quality, and leave circular plasmid mode checked unless the references are known to be linear.
- Click **Run BLAST / Align**. In the current MVP this uses the local pairwise alignment backend. The button keeps the future BLAST+ workflow visible, but reports and summaries label the backend as local alignment unless BLAST+ integration is actually implemented.
- After the run, the results table shows selected plasmid, confidence, QC status, orientation, identity, query coverage, variant counts, coding mutation counts, unexpected segment counts, warning messages, and report path.
- Select a row to open the HTML report, open the JSON report, open the output folder, or copy the summary row.

The app writes:

- One detailed HTML report per read when HTML output is enabled.
- One JSON report per read when JSON output is enabled.
- `index.html`, a batch summary page linking to detailed reports.
- `validation_summary.csv`, a compact table for comparison against manual SnapGene review.

Status interpretation is conservative:

- `PASS`: strong match with no concerning variants in the assessed region.
- `PASS_WITH_NOTES`: only lower-risk notes such as synonymous or noncoding differences.
- `WARNING`: low confidence, ambiguous/shared-backbone mapping, low coverage, unexpected segments, or other manual-review conditions.
- `FAIL`: likely disruptive coding mutation, major indel, very poor identity/coverage, or wrong-reference style result.
- `ERROR`: that read failed to parse or process; the batch continues with remaining reads.

Use **Environment check** in the app, or run `python plasmid_qc_gui.py --check-install`, to see Python, Biopython, AB1, SnapGene, BLAST+, and package import status. BLAST+ is optional; if it is missing or disabled, the app uses local alignment.
## Example Commands

From `the repository root`, run against one reference:

```powershell
python plasmid_qc.py `
  --reference plasmid_qc\examples\reference_example.gb `
  --query plasmid_qc\examples\read_example.fasta `
  --out plasmid_qc\reports\read_example_report.html
```

From `plasmid_qc/`, run against one reference:

```powershell
python -m plasmid_qc.cli `
  --reference examples\reference_example.gb `
  --query examples\read_example.fasta `
  --out reports\read_example_report.html `
  --json-out reports\read_example_report.json
```

Search a local plasmid library and automatically select the best reference:

```powershell
python -m plasmid_qc.cli `
  --library examples\plasmid_library `
  --query examples\library_read_insert_b.seq `
  --out reports\library_read_insert_b_report.html
```

Report a long unexpected read segment and search its possible origin in the local library:

```powershell
python -m plasmid_qc.cli `
  --library examples\unexpected_library `
  --query examples\library_read_unexpected.seq `
  --out reports\library_read_unexpected_report.html
```

Check dependency and parser availability:

```powershell
python -m plasmid_qc.cli --check-install
```

Useful options:

- `--check-install`
- `--reference path\to\plasmid.gb` or `--library path\to\plasmid_library`
- `--linear` or `--circular`
- `--min-quality 20`
- `--reference-name MyPlasmid`
- `--no-aa`
- `--json-out reports\sample.json`

## Library Search Behavior

Library mode parses every supported reference file in the folder, aligns the read in forward and reverse-complement orientation, treats references as circular by default, and ranks candidates by:

- Percent identity
- Aligned query coverage
- Alignment score
- Whether the aligned region overlaps insert-specific features rather than only common backbone features

The report lists the top 5 candidate plasmids with identity, query coverage, aligned region, overlapping features, and confidence level. If the best read maps mainly to common backbone features such as AmpR, ori, WPRE, LTR, or promoter, the report warns that plasmid identity is not uniquely confirmed and recommends sequencing across an insert-specific or junction-specific region.

## Unexpected Sequence Segments

In library mode, the tool also checks whether the selected alignment leaves query sequence unsupported by reference coordinates. Segments longer than 20 bp are reported as `unexpected sequence segment`. Each segment is searched locally against all plasmid sequences and annotated feature sequences in the library using pairwise alignment. Possible origins include feature name, source plasmid, identity, aligned length, match type, source region, and orientation.

This is intentionally cautious. The tool does not automatically call these segments true insertions unless the alignment quality and read quality support that interpretation. Chromatogram inspection is still needed for mixed-template or double-peak cases.

## Real-world recommended workflow

- Export plasmids from SnapGene as GenBank (`.gb` or `.gbk`) when possible; this preserves feature annotations more reliably than FASTA.
- Use AB1 chromatogram files for Sanger reads when possible so per-base Phred quality can be used for trimming and variant confidence.
- Use both forward and reverse reads when confirming CDS changes, insert boundaries, or junctions.
- Interpret uncovered reference regions as unknown/not assessed, not deleted.
- Manually inspect chromatograms when the report shows low quality, ambiguous mapping, unexpected sequence segments, possible mixed template, or any result that would affect a clone decision.

## What The Report Contains

The HTML report includes:

- Summary and QC status
- Top candidate plasmids when library mode is used
- Unexpected sequence segment annotations when long unaligned query sequence is detected
- Feature-aware nucleotide alignment blocks
- Variant table with feature overlap and CDS consequence
- Simple SVG feature/read/variant map

The JSON report contains the same structured data for future GUI work.

## Current Limitations

- It is not a full SnapGene replacement.
- It stores whether AB1 chromatogram trace data are present, but it does not visually inspect chromatogram peaks yet.
- It cannot confidently distinguish true mixed-template sequencing from a real duplicated insert without chromatogram-level analysis.
- Uncovered regions are reported as unknown/not assessed, not deleted.
- Library mode aligns one read independently against each local reference and does not yet build paired-read consensus.
- Unexpected sequence segment origins are local pairwise-alignment hints, not BLAST-confirmed annotations.
- Complex CDS structures are reported as `CDS consequence not assessed: complex CDS structure` rather than guessed.
- Complex or ambiguous biological events may need manual review.

## Future Features

The code is organized so future versions can add:

- Plasmid library database metadata and indexing
- Automatic batch alignment against all local plasmids for many reads
- BLAST+ integration
- Unexpected insert annotation by BLASTing unaligned query segments
- Paired forward/reverse read consensus
- Richer desktop GUI features and optional web UI

## Development

Run tests from the workspace root:

```powershell
# Run from the repository root
python -m pytest -q
python -m compileall -q plasmid_qc\plasmid_qc plasmid_qc.py plasmid_qc_gui.py
```

The modules are intentionally small:

- `diagnostics.py`: install and parser availability checks
- `io.py`: reference/query parsing
- `trimming.py`: sequence cleanup and Phred end trimming
- `alignment.py`: local read-to-reference alignment with circular coordinate mapping
- `library.py`: local plasmid library discovery, ranking, and shared-backbone warning logic
- `unexpected.py`: long unaligned query segment extraction and local origin search
- `variants.py`: SNV/indel calling from the final pairwise alignment
- `features.py`: feature extraction and overlap helpers
- `consequences.py`: CDS consequence annotation
- `report_html.py` and `report_json.py`: output rendering
- `batch.py`: resilient desktop/batch validation helpers and summary index rendering
- `gui_app.py`: optional PySide6 desktop application
- `cli.py`: command-line interface
## Validating on real local data

Keep real lab files outside version-controlled fixtures. The repository ignores `real_data/` via `.gitignore`.

Recommended local structure from `the repository root`:

```text
real_data/
  plasmids/
    *.gb
    *.gbk
    *.dna
    *.fasta
  reads/
    *.ab1
    *.seq
    *.fasta
    *.fastq
  expected/
    expected_calls.csv
  reports/
  validation_summary.csv
```

Run batch validation:

```powershell
cd plasmid_qc
python -m plasmid_qc.cli validate-real-data `
  --library ..\real_data\plasmids `
  --reads ..\real_data\reads `
  --out-dir ..\real_data\reports `
  --summary ..\real_data\validation_summary.csv
```

Optional expected calls file at `real_data\expected\expected_calls.csv`:

```csv
read_file,expected_plasmid,expected_status,expected_notes
colony1_F.ab1,pMyPlasmid,PASS,manual SnapGene match
colony2_R.ab1,pOtherPlasmid,WARNING,backbone-only read
```

The batch command writes one HTML and one JSON report per read. Report names are sanitized for Windows and use:

```text
sample_read_name__selected_plasmid__QCSTATUS.html
sample_read_name__selected_plasmid__QCSTATUS.json
```

`validation_summary.csv` contains one row per read with selected plasmid, confidence, QC status, orientation, coordinates, identity, query coverage, variant counts, unexpected segment count, shared-backbone warning, report paths, and optional expected-call comparison columns.

Use the summary as a triage table against manual SnapGene review. Treat `WARNING` rows as requiring inspection, especially when the read maps only to shared backbone, does not cover insert/CDS features, has poor AB1 quality after trimming, contains unexpected sequence segments, or disagrees with `expected_calls.csv`. Uncovered regions are unknown, not deletions.



