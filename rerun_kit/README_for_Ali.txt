Lp(a)HORIZON MR: rerun kit (plain-English instructions)

What this does
  One command rebuilds the Python environment, reruns every analysis behind the letter, abstracts and supplement, and checks
  each of the 148 numbers in the numbers ledger. The last line says RESULT: PASS (everything matched) or RESULT: FAIL
  (it lists each number that did not match).

What you need (one time)
  1. A Mac with an internet connection.
  2. Python 3.11 or newer. Check by typing  python3 --version  in Terminal. If it says 3.9 or "command not found",
     install Homebrew (https://brew.sh) and then type:  brew install python@3.13
  3. On an Apple-silicon Mac (M1/M2/M3/M4), PLINK needs Rosetta. If step 2/5 below fails, type:
     softwareupdate --install-rosetta --agree-to-license

How to run it
  1. Unzip the package. Open Terminal.
  2. Type  cd  followed by a space, drag this run_on_mac folder into the Terminal window, and press Return.
  3. Type  bash run_all.sh  and press Return.
  4. Wait about 5-15 minutes. You will see five steps (Python, PLINK, data, analysis, comparison).
  5. The last lines show how many numbers matched and RESULT: PASS or RESULT: FAIL.

Optional: full provenance check
  bash run_all.sh --check-downloads
  This also downloads the original public summary-statistics files (about 5 GB: Neale Lab UK Biobank, FinnGen R12,
  GWAS Catalog stroke files) into data_raw/ and confirms that every row of the bundled extracts matches them. Expect
  30-90 minutes depending on your connection. Files already in data_raw/ are not downloaded again.

What is in this folder
  run_all.sh            The one command.
  requirements.txt      Exact Python package versions (numpy, pandas, scipy).
  code/                 The analysis scripts (the same ones used for the papers; paths are filled in automatically).
  data/                 Small extracts of public summary statistics (only the rows the analysis reads), the 1000 Genomes
                        European LD reference subsets, and SHA256SUMS.txt (checked on every run).
  expected/numbers_ledger.csv   The numbers the papers report; the rerun is compared with these.
  unpack.py, compare_ledger.py, verify_extracts.py   Helpers called by run_all.sh.
  After a run: work/ (all outputs), logs/ (one log per script), .venv/ and bin/ (Python environment and PLINK).
  You can delete work/, logs/, .venv/, bin/ and data_raw/ at any time.

Notes
  No individual-level data are used or included. Numbers may differ from the ledger only in the last printed decimal
  (counted separately as "within last-digit rounding"); anything else is reported as FAIL.
  The run was tested on the analysis computer on December 13, 2026 (ET): 148 of 148 numbers matched exactly.
