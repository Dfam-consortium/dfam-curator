# Dfam Seed Alignments

## What Is a Dfam Seed Alignment?

A Dfam seed alignment is a curated multiple sequence alignment (MSA) of genomic instances
(copies) of a repetitive element family, together with the family's metadata.  It is the
primary submission artefact for a Dfam entry: everything from the consensus sequence to the
taxonomic scope of the family is derived from it.

Each family in the database is represented by one **seed alignment record**.  The record
contains two things:

1. **Metadata** — who described the family, what it is classified as, which organisms it
   occurs in, literature references, and so on.
2. **Multiple sequence alignment** — the actual genomic copies that were used to build or
   verify the consensus, aligned column-by-column so that homologous positions are in register.

The format used to store both of these together is **Stockholm 1.0**, a plain-text alignment
format that was developed for the Pfam and Rfam databases and later adopted by Dfam.

---

## Stockholm 1.0 Format Overview

A Stockholm file is a sequence of one or more records, each delimited by a header line and a
terminator line:

```
# STOCKHOLM 1.0
...annotation lines...
...sequence rows...
//
```

There are three kinds of annotation lines:

| Prefix  | Meaning                                     |
|---------|---------------------------------------------|
| `#=GF`  | Per-**f**ile (record-level) metadata field  |
| `#=GC`  | Per-**c**olumn annotation (one value per alignment column); Dfam uses `RF` and `MM` |
| `#=GS`  | Per-**s**equence metadata (not used in Dfam) |
| `#=GR`  | Per-**r**esidue annotation (not used in Dfam) |

Stockholm has **no free-text comment syntax**.  Every line beginning with `#` must use one of
the structured prefixes above — plain `# comment` lines are not valid inside a record.

### Sequence rows

Each aligned sequence is written as a name, whitespace, and the aligned sequence string:

```
GCA_000001405.15:chr1:100-200_+    ACGT..ACGT
```

- All sequence rows in a record must have the same aligned length.
- Dfam has adopted the **Smitten** identifier format (see
  [MSA Sequence Identifiers](#msa-sequence-identifiers) below).

#### Gap characters

Stockholm permits four gap characters — `-` (dash), `.` (period), `_` (underscore) and
`~` (tilde) — and `stk` reads all four.  **Dfam has standardized on `.` (period).**  A file
using any of the others is accepted but `stk lint` reports a warning (`seq_nonstandard_gap`),
one per sequence row, naming the character it found.

Whitespace is never a gap.

```
GCA_000001405.15:chr1:100-200_+    ACGT..ACGT      # Dfam convention
GCA_000001405.15:chr1:100-200_+    ACGT--ACGT      # read, but warned
```

#### One line per sequence — block format is not accepted

Stockholm allows a long alignment to be split into **blocks**: the alignment is broken into
column ranges, each sequence appears once per block, and the blocks are separated by blank
lines.  At this time Dfam does not permit the use of block format and requires that each
seed sequence appears on a single line.

### The `#=GC RF` line

The RF (reference/consensus) line is a per-column annotation that encodes the consensus
sequence of the family (derived from the MSA).  It uses IUPAC/IUB ambiguity codes for 
columns with mixed bases and `.` for gap-only columns.  In older versions of Dfam 
Stockholm files the characters `X` or `x` were used to indicate consensus occupancy 
columns for use with the HMMER hmmbuild tool.

By default the RF line is expected to be the consensus called from the alignment.  A curator
who has hand-built the consensus instead should say so with the [`CT` field](#ct--consensus-type).

### The `#=GC MM` line

The MM (model mask) line is an optional per-column annotation, defined by HMMER, that marks
alignment columns lying within a **masked range**:

| Character | Meaning                                              |
|-----------|------------------------------------------------------|
| `m`       | The column lies within a masked range                |
| `.`       | The column is not masked                             |

For a match state built from a masked column, `hmmbuild` emits background frequencies rather
than the frequencies observed in the alignment.  In other words, the column still contributes
to the length and architecture of the model, but carries no information content — it neither
adds to nor subtracts from a match score.  This is the mechanism to use when a region of the
family should be kept in the model for spacing reasons but should not itself drive matches —
for example a simple-repeat or otherwise low-complexity stretch that would generate spurious
hits.

```
#=GC RF    CAGACTTGATGCACGACGTAAACGTGACT
#=GC MM    ..........mmmmmmmm...........
```

Rules:

- Only `m` and `.` are valid characters (lower-case `m`; `stk lint` reports
  `mm_invalid_chars` otherwise).
- The line must be exactly as wide as the `#=GC RF` line and the sequence rows
  (`mm_length_mismatch`).
- The field is optional.  A record with no `MM` line is treated as fully unmasked.

Note that `stk` writes `#=GC RF` immediately before the sequence rows and any other `#=GC`
annotation, including `MM`, immediately after them.  Both placements are valid Stockholm and
are read correctly by HMMER.

Dfam imports only `RF` and `MM`.  Other Stockholm per-column annotations (`SS_cons`,
`PP_cons`, and so on) are passed through the file but ignored, and `stk lint` notes them with
an INFO (`unknown_gc_tag`).

---

## Minimal Example

The smallest valid Dfam seed record contains the five required metadata fields, an RF line,
and at least one sequence row:

```
# STOCKHOLM 1.0
#=GF DE    Short interspersed nuclear element, type 1
#=GF AU    Smith J
#=GF TP    Interspersed_Repeat;SINE/ID
#=GF OC    Mammalia
#=GF SQ    1
#=GC RF    CAGACTTGATGCACGACGTAAACGTGACT
seq1       CAGACTTGATGCACGACGTAAACGTGACT
//
```

This record has no accession (it has not yet been accepted into Dfam), no literature
references, and only two sequences.  It is the minimum that dfam-curator validation
tool `stk lint` will accept without errors.

---

## More Complete Example

A more complex submission will normally include an optional name (ID field), longer 
description (CC fields), publications (RN/RM fields), cross-database references (DR fields), 
and multiple well-annotated sequences.  Here's an example of a more complete record, 
with all of these:

```
# STOCKHOLM 1.0
#=GF DE    MER3822 internal sequence
#=GF AU    Robert Smith
#=GF TP    Interspersed_Repeat;LTR/ERV1
#=GF OC    Bos taurus
#=GF OC    Homo sapiens
#=GF SQ    3
#=GF RN    [1]
#=GF RM    12490638
#=GF DR    Repbase; MER4-int
#=GF CC    Internal sequence of the MER4 family of LTR retrotransposons.  This
#=GF CC    family can be described fully here using any number of CC lines.
#=GC RF                                    CAGACTTGATGCACGACGTAAACGTGACT.GGATCGCCCTAGATCGCGATCGATCGATCG
GCA_000001405.15:chr1:1234567-1234627_+    CAGACTTGATGCACGACGTAAACGTGACTCGGATCGCCCTAGATCGCGATCGATCGATCG
GCA_000001405.15:chr5:9876543-9876603_-    CAGACTTGATGCACGACGTAAACGTGACT.GGATCGCCCTAGATCGCGATCGATCGATCG
GCA_000001405.15:chr7:5555000-5555060_+    CAGACTTGATGCCCGACGTAAACGTGACT.GGATCGCCCTAGATCGCGATCGATCGATCG
//
```

Notes on this example:

- Upon acceptance to Dfam this record will be updated with a `AC` field providing the 
  accession and version suffix.
- Two `OC` lines together say: "this family is found in Bos taurus, and in Homo sapiens". 
  This encoding supports both clade level assignment as well as evidence for 
  horizontal transfer.
- The publication information currently supports PMID identifiers only.  To specify a
  publication provide `RN` (the reference-order tag) **first**, followed immediately by
  `RM` (the PubMed ID).  `RN` must precede all other fields in its block — `stk lint`
  will report an error if that ordering is violated, and `stk edit --set` will reorder
  fields automatically.  Additional publications may be encoded with `RN [2]` and so on.
  Dfam will soon be replacing the PubMed specification with a DOI one.  Once a family
  has been accepted to Dfam additional fields will be automatically populated with
  publication title, authors, and journal (`RT`, `RA`, `RL`).
- The RF line contains the consensus for the three sequences, and is called using specific
  consensus caller used by Dfam ( found in the dfam-curator toolkit ).
- Sequence names follow the Smitten format (assembly accession, sequence identifier, coordinates,
  strand).

---

## Required Fields

The following `#=GF` fields and the `#=GC RF` line are **required**.  `stk lint` will report
an `ERROR` for any record that is missing one.

| Field      | Meaning                                                  |
|------------|----------------------------------------------------------|
| `DE`       | Short description of the family (max 80 characters, one line) |
| `AU`       | Author(s) who created or curated this record             |
| `TP`       | Classification path in the RepeatMasker hierarchy        |
| `OC`       | Taxonomic scope — one or more scientific taxon names     |
| `SQ`       | Number of sequence rows (must equal the actual count)    |
| `#=GC RF`  | Consensus / reference annotation (one character per alignment column) |

---

## Field Reference

### `AC` — Accession

The Dfam accession number.  Format: `DF` or `DR` followed by 9 digits, with an optional
version suffix (e.g. `DF000000001`, `DR000123456.2`).

> **`AC` is assigned by Dfam, not by the submitter.**  It appears only on families that have
> already been released in the database.  **Do not put an `AC` field on a new submission** —
> and never invent one.  It is not a required field, and a record without one is perfectly
> valid.

- Accessions beginning with `DF` are curated families.
- Accessions beginning with `DR` or "Dfam Raw" families are uncurated families 
  that have been generated by de novo TE identification tools.
- Records submitted for the first time will not have an `AC` field yet.  Once assigned, `AC`
  becomes the stable, authoritative identifier for the family.
- The presence of an `AC` is what tells Dfam "this record **replaces** the already-released
  family with this accession".  An invented accession that happens to be well-formed (e.g.
  `DR0000001`) is therefore read as an update to a real, unrelated family rather than as a
  new submission.
- Because a plausible-looking invented accession cannot be told apart from a real one by format
  alone, `stk lint` reports an INFO line (`ac_update_records`) counting how many records in the
  file carry an `AC`, and naming them.  If you did not intend those records to update existing
  Dfam families, remove the `AC` field.

### `ID` — Identifier (name)

A short human-readable name for the family (max 45 characters).

- Providing a name is not required, but it is highly recommended for curated families or
  families that appear specifically in publications.  For example, a 2,000 family library
  produced by a de novo tool does not need family-level names, but a deeply curated library
  of 200 families that are described in a publication should have names.
- Must be **unique** within file and must not already exist in Dfam (unless the record
  carries an `AC` field marking it as an update to the existing Dfam family).
- Names generated by automated pipelines such as RepeatModeler (e.g.
  `rnd-3_family-101`) are almost always non-unique and will typically fail the uniqueness
  check.  Rename families to something descriptive before submission.
- Names should be limited to alphanumeric and common delmiters 
  such as `-`, `_`, `.`, and `:`.  In addition, names must not be purely numeric.

### `DE` — Description

A concise one-line description of the family (max 80 characters, one line only).

Examples:

```
#=GF DE    Short interspersed nuclear element, type 1
#=GF DE    Long terminal repeat of the HERV-K endogenous retrovirus

or for de novo generated families a one-line description might be:

#=GF DE    Repetitive element family identified in Gadus morhua
```

### `AU` — Author

Who created or curated this seed alignment.  Use **`First Last`** for each author,
with multiple authors separated by **semicolons**.  Commas are not allowed as
separators because they appear in some names.

```
#=GF AU    Barbara McClintock
#=GF AU    Pita Enriquez-Lopez; Weidong Bao
```

The older `Last Initial` convention (`Smith J`) is **no longer accepted** — spell out the
given name.  Multiple `AU` lines are allowed, and each line may itself carry several
semicolon-separated authors.

Curators who have an ORCID may prefix their name with it:

```
#=GF AU    ORCID:0000-0001-2345-6789 Barbara McClintock
#=GF AU    ORCID:0000-0002-1825-0097 Josiah Carberry; Weidong Bao
```

The ORCID is written as `ORCID:` immediately followed by the bare
`xxxx-xxxx-xxxx-xxxx` identifier (the final group may end in `X`, the ORCID check digit),
then a space, then the author's name.  The prefix applies only to the author it precedes,
so a mix of credited and uncredited authors on one line is fine.  An ORCID must not be
repeated within a single `AU` field.

ORCIDs are optional but encouraged: they are what lets Dfam credit a curator unambiguously
rather than guessing among everyone who shares their name.  `stk lint` reports an INFO line
(`orcid_missing`) counting how many records name at least one author without one.

Formats that `stk lint` flags as **errors**:
- Single-letter first name: `B McClintock`
- Old `Last Initial` style: `McClintock B`, `Smith J`
- The same ORCID used twice in one `AU` field

Formats that `stk lint` flags as **warnings**:
- Any period in a name word: `B. McClintock`, `Barbara J. McClintock`, `A.F.A. Smit`
- Comma-separated lists: `Barbara McClintock, Roy Britten`
- Missing space (single token): `McClintock`
- A colon outside an `ORCID:` prefix
- An `ORCID:` prefix with no name after it, or a malformed identifier

A single-letter middle initial *without* a period is accepted: `Barbara B McClintock`.

### `SE` — Source

Where the consensus or the seed sequences were originally obtained from (max 80 characters).

```
#=GF SE    RepeatModeler 2.0
#=GF SE    Repbase:AluSx
```

### `TP` — Type / Classification

The classification string describing where this family sits in the **RepeatMasker hierarchy**.
It is a semicolon-delimited path from the root class down to the family type.

```
#=GF TP    Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;Retrotransposon;Long_Terminal_Repeat_Element;Gypsy-ERV;Retroviridae;Orthoretrovirinae;ERV1
#=GF TP    Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;LINE-dependent_Retroposon;SINE;7SL-RNA_Promoter;No-core;L1-dependent;Alu
#=GF TP    Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition;Transposase;Tc1-Mariner;Tc1
#=GF TP    Tandem_Repeat;Satellite;Centromeric
```
or shorthand aliases for each may be used:

```
#=GF TP    LTR/ERV1
#=GF TP    SINE/Alu
#=GF TP    DNA/TcMar-Tc1
#=GF TP    Satellite/centromeric
```

When using `stk lint` with the `--classification` option, the value is validated against the
official Dfam classification list found [at the Dfam website](https://www.dfam.org/classification/tree).
See the TSV file for the full list of valid classifications including the shorthand "type/subtype"
format for each.


### `OC` — Organism / Taxonomic Scope

One or more lines identifying the taxonomic scope of the family.  Each `OC` value must be a
**scientific name** (species or higher-rank taxon name) recognised by NCBI Taxonomy.

```
#=GF OC    Homo sapiens
#=GF OC    Mammalia
#=GF OC    Eukaryota
```

Multiple `OC` lines are valid in a single family record and may be used to identify
specify the scope of horizontally transfer.

When using `stk lint` with the `--taxonomy` option, each value is validated against a list of
NCBI scientific names, common names, and aliases.  

### `SQ` — Sequence count

The number of sequence rows in the record.  Must be a non-negative integer and must exactly
match the number of sequence rows that follow.

```
#=GF SQ    47
```

### `TD` — Target site duplication

The target site duplication (TSD) consensus sequence, written using IUB ambiguity codes. [optional]

```
#=GF TD    TTAAAA
#=GF TD    TA
```

When only the length of the typical TSD is known the length may be encoded as a string
of Ns.  For example a family with 5bp TSDs would be encoded as:

```
#=GF TD  NNNNN
```

### `CT` — Consensus type

Describes how the `#=GC RF` consensus was produced.  The field is optional; when it is
absent the Dfam default consensus caller is used. [optional]

The current supported alternatives are:

| Word        | Meaning                                                            |
|-------------|--------------------------------------------------------------------|
| `handbuilt` | The consensus was authored or adjusted by a curator, and is not reproducible by calling the consensus from the alignment |

```
#=GF CT    handbuilt
```

A curator hand-edits a consensus when the called consensus is not the biologically correct
one — for example when a substitution in the called consensus introduces a spurious in-frame
stop codon, or a deletion introduces a frameshift, that the ancestral element would not have
had.  In such a record the `#=GC RF` line deliberately differs from what the consensus caller
would produce from the aligned copies.

Effect on `stk lint`:

- `stk lint` normally re-calls the consensus from the alignment and warns
  (`rf_consensus_mismatch`) when `#=GC RF` disagrees with it.  When `CT` is `handbuilt`
  that comparison is **skipped**, since a disagreement is the expected state.
- A `CT` value that is not a reserved word is an error (`ct_unknown`).  The consensus check
  still runs in that case.

Note that `stk edit --update-consensus` overwrites `#=GC RF` with a freshly called consensus,
which discards the curator's hand-built version.  Since the stored consensus is then a called
one, the `CT` field no longer describes it and is removed from the record (a note is written
to stderr).

#### Installing a hand-built consensus with `stk map-consensus`

A hand-built consensus is authored outside the alignment, so its residues do not yet
correspond to any column.  `stk map-consensus` aligns it to the record's column profile,
performs the column surgery needed to make it fit, writes it as `#=GC RF`, and sets
`#=GF CT handbuilt`:

```
stk map-consensus --hb handbuilt.fa --select MyFam seed.stk -o seed.mapped.stk
```

Where the hand-built consensus carries an insertion relative to the alignment, the mapping
first tries to place it in columns that are *already* gap columns; only when there is no
room does it insert new columns, gapping every sequence row — and every other per-column
`#=GC` annotation — in step.  Where it carries a deletion, the `#=GC RF` line simply gains a
gap and the alignment is untouched.  Indels are left-aligned, so the same input always
produces the same columns.

Because opening a column is scored well above a single substitution, an equal-length
hand-built consensus is normally absorbed as substitutions with no surgery at all; surgery
happens when the hand-built consensus changes length.  Lower `--gap-open` to force a short
indel that the default declines to make.

The mapping is refused, and nothing is written, when the result would be drastic:

| Check | Default | Meaning |
|-------|---------|---------|
| `--min-identity` | 0.70 | identity to the called consensus over the mapped positions |
| `--max-growth`   | 0.10 | fraction by which the alignment width may grow |
| `--min-coverage` | 0.50 | fraction of the alignment's columns the consensus must span |

On refusal the aligner also checks the reverse complement and says so when it fits markedly
better, since a strand mix-up is the most common cause.  Use `--dry-run` to see the mapping
statistics and the sites of any new columns without writing, and `--force` to apply a mapping
that failed a threshold.

### `FT` — Feature table

Annotation of features located on the family consensus — principally the coding regions
(`CDS`) of autonomous elements.  May appear multiple times.  [optional]

Most families have no coding capacity and carry no `FT` at all.

A feature is written as a **key + location** line followed by zero or more **qualifier**
lines:

```
#=GF FT    CDS 490..4569
#=GF FT    /product="Gypsy-13_AnMou-I_1p"
#=GF FT    /note="SAP domain, zinc finger, retropepsin, reverse transcriptase, ribonuclease H, and integrase."
#=GF FT    /translation="MEVTDKVAELVESFTRTGLVKKCEAKNLSTSGTKEELAARLANLSE..."
```

A line beginning with `/` is a qualifier belonging to the feature above it; any other line
opens a new feature.  That leading `/` is the **only** thing separating the two, so:

> **Qualifier values are never wrapped.**  A `#=GF` value is whitespace-trimmed when read,
> so a wrapped continuation line would come back indistinguishable from a new feature key.
> A long `/translation` is therefore one long line — which also makes it directly greppable.

#### Locations

Coordinates are 1-based and refer to the **ungapped `#=GC RF` consensus**, not to alignment
columns.  The grammar is deliberately small:

| Form | Meaning |
|------|---------|
| `490..4569` | a single span |
| `join(a..b,c..d,…)` | segments concatenated, in the order given |
| `5133..5095` | **descending coordinates mean the minus strand** |

Note the last row.  This is inherited from Repbase, and it is *not* standard EMBL — Repbase
never writes `complement()`, and never writes the `<`/`>` partial markers either.  A stock
EMBL location parser will silently read these forward and produce nonsense.  `stk lint`
rejects `complement()`, `<`, and `>` rather than guessing at them.

Segments of a `join` may **overlap**, and the overlap is not an error.  Repbase builds a CDS
for a frameshift-degraded consensus by chaining the maximal stop-to-stop ORF in each reading
frame; two such ORFs in different frames necessarily overlap, since their stop codons fall in
unrelated places.  A `join` may equally *skip* three bases, which steps over an in-frame stop
codon the curator judged not to be ancestral.

> **A `/translation` imported from Repbase is a reconstruction, not an observed protein.**
> Where a location's segments overlap, the overlapping bases are translated twice in two
> different frames, so a stretch of roughly `overlap/3` residues at each junction corresponds
> to no correct reading of the consensus.  This is sound as a record of *which domains are
> present*, which is what Repbase intends by it.  It is not suitable for protein domain
> modelling without trimming the junctions first.

#### Effect on `stk lint`

| Check | Severity | Fires when |
|-------|----------|------------|
| `ft_orphan_qualifier` | warn | a `/qualifier` line has no feature above it |
| `ft_no_location` | warn | a feature key has no location |
| `ft_location_invalid` | warn | the location is outside the grammar above |
| `ft_coord_out_of_range` | warn | a coordinate exceeds the ungapped `RF` length |
| `ft_cds_span_not_codons` | warn | a `CDS` span is not a multiple of 3 |
| `ft_translation_mismatch` | warn | a `CDS` `/translation` differs from the translated consensus |

`ft_translation_mismatch` translates the `CDS` location on the ungapped `RF` under the standard
genetic code.  IUB ambiguity codes give a residue when every expansion agrees (`GTN` is `V`), and
`X` otherwise.  One terminal stop (`*`) on either side is ignored.  It is skipped for a feature that
already fails a location, range or span check.

All `FT` checks are warnings: some Repbase families carry these defects, and they should not
stop a record being converted.

As with `CT`, note that `stk edit --update-consensus` rewrites `#=GC RF`.  `FT` coordinates
are relative to that consensus, so they no longer describe it once it changes.

### `KD` — Kimura Divergence

A numeric measure of sequence divergence within the seed alignment. [optional]

### `BM` — Build method

Freeform description of the command or pipeline used to build the alignment. [optional]

```
#=GF BM    RepeatModeler 2.0
```

### `RN` / `RM` / `RD` — Literature reference block

A structured literature citation.  Each reference block begins with `RN [N]` (a sequential
reference number in square brackets), followed by at least one of:

| Tag | Meaning                                      |
|-----|----------------------------------------------|
| `RN` | Reference number — **must come first**, format `[N]` |
| `RM` | PubMed ID                                   |
| `RD` | DOI (bare, e.g. `10.1093/nar/gkl1049`, or as a `https://doi.org/` URL) |

Every reference block must have `RN` followed by at least one of `RM` or `RD`, and at most
one of each.  `stk lint` checks each block on its own: it reports an error if `RM`/`RD` is
present without `RN`, if an `RN` has no lines of its own, or if one block has two `RM` or
two `RD` lines.  `stk edit --set` will automatically reorder fields into the correct
sequence if they are supplied out of order, keeping each `RM`/`RD` with its own `RN`.

> **Note:** `stk edit` and `stk map-consensus` before 0.6.13 moved every `RD` line after
> the last reference, so in a record with two or more references the DOIs ended up under
> the wrong `RN`.  Files written by those versions should be linted with 0.6.13 or later
> (`ref_block_empty`, `ref_block_duplicate`).  A record where a single DOI moved under
> another reference's PubMed ID is not detectable from the file alone.

By default `stk lint` makes live HTTP requests to verify that each PubMed ID and DOI
actually resolves.  Pass `--no-network` to skip this.  bioRxiv/medRxiv version suffixes
(e.g. `10.1101/2024.01.27.577580v2`) are automatically stripped before resolving since
`doi.org` only registers the base DOI.

> **Note:** The standard Stockholm tags `RT` (title), `RA` (authors), and `RL` (journal)
> are **not imported by Dfam** and will be silently ignored.  `stk lint` warns if they are
> present.  Use `RM` or `RD` to link publications.

### `DR` — Database cross-reference

A cross-reference to an external database. [optional]

```
#=GF DR    Repbase; AluSx
#=GF DR    WikiPedia; Alu_element
```

### `CC` — Long description

Free-form plain-text notes intended for human readers.  May appear multiple times.

```
#=GF CC    Internal portion of a full-length MLT1 element.
#=GF CC    Consensus matches RepBase entry MLT1A0 at >95% identity.
```

### `**` — Private / curator annotation

Curator working notes not intended for public display.

---

## Special Topics

### Family Identifiers: `AC` vs `ID`

Dfam uses two identifiers with very different semantics:

**`AC` (accession)** is the stable, permanent handle assigned by Dfam.  Once a record is
accepted, its accession never changes.  Use it in scripts, pipelines, and cross-references;
it is the only identifier guaranteed to remain valid across database updates.

**`ID` (name)** is a human-friendly label.  Names can be renamed when a family is
reclassified or when a naming conflict is resolved.  They are typically preserved by
demotion to a family alias.  Names are unique within Dfam. 

For new submissions, the `AC` field will be absent until the record is accepted.  Duplicate
`ID` values in the same file or between the file and the current release are considered errors
unless the records contain a `AC` (which marks it as an update to an existing Dfam entry).

Automated pipeline names (e.g. `rnd-3_family-101` from RepeatModeler) must be replaced with
meaningful names before submission.  They are almost always non-unique and will fail the
`stk lint` uniqueness check.

### Taxonomic Labels (`OC` and NCBI Taxonomy)

Dfam uses scientific taxon names from **NCBI Taxonomy** to label the organisms in which a
family has been found.  Every `OC` value must be a recognised scientific name:

- Use **binomial names** for species: `Homo sapiens`, `Mus musculus`
- Use **higher-rank names** for broader scope: `Mammalia`, `Eukaryota`, `Metazoa`
- Do **not** use NCBI taxon IDs — use the scientific name.

When uncertain whether a name is valid, run `stk lint --taxonomy` which will suggest
correctly spelled names via fuzzy matching or common-name lookup.

Multiple `OC` lines are acceptable and encouraged when the family is documented in several
related species.

### Classification (`TP`)

The `TP` field places the family in the **RepeatMasker classification hierarchy**, a
semicolon-delimited path:

```
Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;Retrotransposon;Long_Terminal_Repeat_Element;Gypsy-ERV;Retroviridae;Orthoretrovirinae;ERV1
Interspersed_Repeat;Transposable_Element;Class_I_Retrotransposition;LINE-dependent_Retroposon;SINE;7SL-RNA_Promoter;No-core;L1-dependent;Alu
Interspersed_Repeat;Transposable_Element;Class_II_DNA_Transposition;Transposase;Tc1-Mariner;Tc1
```

Use `stk lint --classification <file>` to validate the `TP` value against the official Dfam
classification list.  When in doubt about the appropriate classification, consult the
[Dfam classification browser](https://dfam.org/classification) or use a broad type such as
`Interspersed_Repeat;Unknown` as a temporary placeholder.

### MSA Sequence Identifiers

Every sequence row in a Dfam seed file uses a **Smitten-format identifier** that encodes the
precise genomic location of the copy:

```
GCA_000001405.15:chr1:1234567-1234627_+
```

The components are:

| Component             | Example                | Description                      |
|-----------------------|------------------------|----------------------------------|
| Assembly accession    | `GCA_000001405.15`     | NCBI/ENA assembly accession      |
| Chromosome / scaffold | `chr1`                 | Sequence name within the assembly |
| Coordinates           | `1234567-1234627`      | 1-based, fully-closed interval |
| Strand                | `+` or `-`             | Orientation of the copy          |

Using public database accessions (rather than local file paths or custom labels) is important
because Dfam's downstream algorithms rely on being able to retrieve the flanking sequence for
target-site duplication analysis and family extension.  Instances labelled with private or
opaque names cannot be used in these analyses.

For more details on the Smitten identifier specification, including alternative formats and
version history, see the [Smitten GitHub repository](https://github.com/Dfam-consortium/Smitten.git).

---

## Validating Your File

Use the `stk lint` command to check a seed file before submission:

```sh
# Tier-1 checks only (format and field validation):
stk lint my_families.stk

# Additionally validate that the sequence coordinates and sequences
# map to the assembly
stk lint --genome GCA000382302.fna \
         my_families.stk
```

Tier-1 errors are always reported.  Tier-2 checks require the corresponding reference files
and validate field values against external databases.

Common issues flagged by `stk lint`:

| Check                  | Severity | Meaning                                        |
|------------------------|----------|------------------------------------------------|
| `no_records`           | ERROR    | The file has no `# STOCKHOLM 1.0` record at all (wrong file, or empty) |
| `missing_required_field` | ERROR  | `DE`, `AU`, `TP`, `OC`, or `SQ` is absent     |
| `rf_missing`           | ERROR    | `#=GC RF` line is absent                       |
| `sq_mismatch`          | ERROR    | `SQ` count does not match actual sequence rows |
| `seq_invalid_chars`    | ERROR    | Sequence row contains a character that is neither an IUB code nor a gap |
| `seq_nonstandard_gap`  | WARN     | Sequence row uses `-`, `_` or `~` as a gap instead of `.` |
| `block_format`         | ERROR    | Blank line splits the alignment into interleaved blocks |
| `id_too_long`          | ERROR    | `ID` exceeds 45 characters                     |
| `de_too_long`          | ERROR    | `DE` exceeds 80 characters                     |
| `ac_format`            | ERROR    | `AC` does not match `DF/DR` + 7 or 9 digits    |
| `duplicate_id`         | ERROR    | Same `ID` used in two records without `AC`     |
| `ac_update_records`    | INFO     | Count of records carrying an `AC` (these update existing Dfam families) |
| `orcid_missing`        | INFO     | Count of records naming an author without an ORCID |
| `au_format`            | ERROR    | `AU` token uses abbreviated/single-letter first name, `Last Initial` style, or duplicate ORCID |
| `au_format`            | WARN     | `AU` token uses abbreviated initials with periods, commas, colons, or missing space |
| `ref_block_incomplete` | ERROR    | `RM`/`RD` present without any `RN`             |
| `ref_block_incomplete` | WARN     | A reference (`RN` up to the next `RN`) has neither `RM` nor `RD` |
| `ref_block_empty`      | ERROR    | An `RN` with no `RM`/`RD`/`RT`/`RA`/`RL` line before the next `RN` |
| `ref_block_duplicate`  | ERROR    | Two `RM` or two `RD` lines in one reference; one of them probably belongs to another `RN` |
| `ref_block_order`      | ERROR    | `RM`/`RD` appears before its `RN` line         |
| `citation_fields_unused` | WARN   | `RT`/`RA`/`RL` present but not imported by Dfam |
| `pmid_unknown`         | ERROR    | PubMed ID not found at pubmed.ncbi.nlm.nih.gov (network check) |
| `doi_unknown`          | ERROR    | DOI could not be resolved via doi.org (network check) |
| `rf_consensus_mismatch`| WARN     | `#=GC RF` does not match the consensus called from the alignment (not checked when `CT` is `handbuilt`) |
| `ct_unknown`           | ERROR    | `CT` value is not a reserved consensus-type word |
| `mm_invalid_chars`     | ERROR    | `#=GC MM` contains a character other than `m` or `.` |
| `mm_length_mismatch`   | ERROR    | `#=GC MM` width differs from `#=GC RF` / the alignment |
| `unknown_gc_tag`       | INFO     | `#=GC` annotation other than `RF` or `MM` (not imported) |
| `oc_unknown`           | ERROR    | `OC` value not found in NCBI taxonomy          |
| `tp_unknown`           | ERROR    | `TP` value not found in Dfam classification    |
| `id_in_dfam`           | ERROR    | `ID` already exists in Dfam (add `AC` to update)|
| `unknown_gf_tag`       | INFO     | Unrecognised `#=GF` tag (possible typo)        |

To rebuild the `#=GC RF` line from the alignment before linting:

```sh
stk edit --update-consensus my_families.stk > my_families_rf.stk
stk lint my_families_rf.stk
```
