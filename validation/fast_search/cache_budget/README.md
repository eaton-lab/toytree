# Category-cache budget experiment

Development only; not adopted. Compare 32 MiB and 512 MiB category-state caps on fitted GTR trees. All evaluations passed independent NumPy site/branch/model-gradient checks and retained the same logical evaluation counts. See summary.json. The larger cache requires copying full forward arrays into category captures, so eliminating repeated passes is offset by memory traffic. Fresh-process complete-search/memory tools are prepared but have not been run; no peak-memory claim is made.
