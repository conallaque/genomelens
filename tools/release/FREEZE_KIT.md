# The freeze rehearsal kit

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Three scripts in `tools/release/` that prepare, and check, what is made on the day a version is frozen: a dated snapshot of the committed tree, the two tags, and the identifying
material for a US copyright deposit. They read the repository with read-only `git` and write only into one new folder, or print text. **Nothing is filed or sent, and nothing is
tagged or pushed by a script of the kit**: the tags are a script that is written for a person to read and run. `docs/routes/SNAPSHOTS.md` is the procedure; this is its tools.

Tests: `tests/unit/test_freeze_kit.py`, on synthetic repositories only.

## 1. The snapshot: `freeze_snapshot.py`

```bash
python -m tools.release.freeze_snapshot make   --commit REV --out ~/some/new/folder        # archive, hashes, then the check below
python -m tools.release.freeze_snapshot verify --dir ~/some/new/folder [--repo .]            # any time later, on any copy
```

`make` archives the tree of one commit with `git archive`, so only tracked files can enter it, and writes beside the archive `commit.txt`, `tree.txt` (`git ls-tree -r -l`), a manifest and
`SHA256SUMS`, which `shasum -a 256 -c SHA256SUMS` reads. It refuses an output folder that is inside the repository, not empty or in a synced folder (Desktop, Documents, iCloud Drive), and a
commit whose `.gitattributes` has `export-ignore` or `export-subst` (an archive would then differ from its tree).

`verify` needs only the folder. It checks the hashes of the four files; that the archive's own header names the commit in `commit.txt` and that every member sits under the one folder the
manifest names, with no absolute path, no `..` and nothing but files, folders and links; then it **unpacks the archive** (into a temporary folder that is removed), recomputes every file's git
blob hash and compares each entry with `tree.txt` (mode, hash, and a link's target), and fails on a file the tree lacks (a path outside the tracked files), a file the archive lacks (two
paths that differ only in letter case collide on a case-insensitive disk and show up here), and any difference. The repository's privacy guard must refuse none of the paths. With `--repo`, `tree.txt`
must also equal the commit's listing now.

## 2. The tags: `freeze_tags.py`

```bash
python -m tools.release.freeze_tags --commit REV --remote NAME [--snapshot-date 2027-01-02] [--release v2.0] > make_tags.sh
```

It prints a shell script and runs nothing but `git rev-parse`. The script refuses unless the commit exists, the remote's push address contains "private" and neither tag exists; makes two annotated tags
on the commit's full hash (`snapshot-<date>` and the release tag); pushes **each by its own full refspec**, `refs/tags/X:refs/tags/X`, with `--no-follow-tags`, never with the option that pushes every
local tag and never forced; and prints what the tag points to here and on the remote. The remote is required and has no default.

## 3. The deposit material: `copyright_deposit.py`

```bash
python -m tools.release.copyright_deposit --commit REV --out ~/some/new/folder [--block-config blocks.json] [--pages first25-last25|first10-last10] [--order FILE] [--pdf]
```

It lists the program's tracked source (`*.py` and `*.sh`, not `tests/`, by default; `--include` and `--exclude` change that) in one order (by path, or the order of the file given to `--order`), prints
it as numbered pages (55 rows a page, long lines wrapped at 100 columns), and writes the first twenty-five and the last twenty-five pages as text files (and as PDF files with `--pdf`, when PyMuPDF
is installed: it is optional here as in the product, and `requirements.txt` explains why it is not installed by default (AGPL-3.0, or a commercial license from its maker), with the title, the version and the commit on every page. `--block-config` is a JSON file of what to block out (`files`: path patterns; `ranges`: `{"path", "start", "end"}`; `regexes`);
blocked lines are replaced by block characters of the same length, so the layout stays and the text does not leak, and the tool stops if the blocked-out lines are fifty percent of the deposit or more.
It also writes `MANIFEST.json` (the page ranges, the blocked share, the SHA-256 of each file) and, in `notice-candidates/`, the pages that hold a line that looks like a copyright notice (a third
party's notice may be among them: choosing is for the person depositing). It refuses a path the privacy guard refuses, a binary file, and an output folder in the repository or in a synced folder.

### What the Copyright Office says, and what the kit takes from it

The source is **Circular 61, "Copyright Registration of Computer Programs"**, printed on its last page as **revised 3/2021**, from <https://www.copyright.gov/circs/circ61.pdf> (read on 2026-11-26; the
Office's circular index lists no later version). Page numbers are the circular's. The kit does not interpret it; where it says nothing, the kit's choice is named below.

- **The deposit** (p. 3) is the source code of the specific version registered, preferably as a PDF; the title and the version number go on the first page of the code. Without trade secrets it is the
  first twenty-five and the last twenty-five pages; fifty pages that reasonably represent the first and last portions if the code has no precise beginning, middle or end; the whole code if it is fifty pages
  or fewer, with the Office told; and in every case the page that holds the copyright notice, if there is one.
- **With trade secrets** (pp. 3 to 4) the Office must be told in writing that the code holds them, and the circular lists options. The kit makes two: the first ten and last ten pages with nothing blocked
  out, or the first twenty-five and last twenty-five pages with the trade-secret parts blocked out, the blocked-out parts being less than fifty percent of the deposit. The circular adds that the unblocked
  parts must hold an appreciable amount of copyrightable expression, and that the Office applies the rules strictly; the manifest reports the count of unblocked non-blank lines, and whether that is
  appreciable is not for the kit to say. A listing of fifty pages or fewer is deposited whole, blocked out in the same way. The other options (object code, and the twenty to fifty pages that reasonably represent the first and last portions of code
  with no precise beginning, middle or end) are not made as such: the fifty pages of a long listing are the first and last twenty-five of one ordering of the files, and whether that ordering reasonably represents
  the first and last portions is for the person filing to judge (`--order` changes it).
- **Versions** (p. 2): each version with new copyrightable authorship is a separate work, and a registration for a version covers its new material, not previously published or registered source code,
  public-domain code or a third party's code; the application has a limitation-of-claim field for that. The circular points to Circular 34 for registering several versions of an unpublished program
  together, and to Circular 4 for fees (it states no amount itself).
- **What the circular does not say**, and the kit chooses, each as an option: how many lines make a page (`--lines-per-page`, default 55); how the files of a program of many files are ordered; which
  files are the program's source; how a long line is shown (the line number beside it is not part of the code). A person filing should read the circular and the Compendium sections it names.

## Rehearsing

Run all three on the current main into a scratch folder that is outside the repository and not synced, and read the results; change nothing in the repository:

```bash
R=~/scratch/freeze-rehearsal && mkdir -p $R
python -m tools.release.freeze_snapshot make --commit refs/heads/main --out $R/snapshot
python -m tools.release.freeze_tags --commit refs/heads/main --remote NAME > $R/make_tags.sh      # read it; do not run it
python -m tools.release.copyright_deposit --commit refs/heads/main --out $R/deposit --pdf
```
