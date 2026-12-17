# Development scripts

One-off verification scripts written during refactors (they compare a refactored
module with its original version, or run a real case end to end). They have no
`test_` functions: pytest used to import them as test modules and fail at
collection (relative paths such as `open("cathy_DA.py")`, original files that are
not in the repository). They are kept here for reference and are not collected by
`pytest pyCATHY/tests`.

Run one from the folder it expects, e.g. `cd pyCATHY/DA && python ../../dev/scripts/test_log10_cov.py`.
