# Public-release checklist

Before uploading version 1.0.0:

1. confirm that the MIT code licence and CC BY 4.0 derived-data licence remain
   appropriate for the public release;
2. confirm the repository URL in `CITATION.cff` and add the archival DOI when available;
3. replace the provisional citation message with the accepted manuscript
   citation;
4. run `Rscript tests/run_tests.R`, `Rscript run_demo.R`, and
   `Rscript tests/compare_expected_outputs.R` on a clean checkout;
5. verify that `metadata/file_manifest.csv` and the release ZIP checksum match
   the uploaded assets;
6. create a versioned release rather than linking the manuscript to a moving
   development branch.

The repository description should state that the included daily temperature
data are synthetic and that the archive reproduces the minimal numerical
workflow, not the manuscript's complete global analysis dataset.
