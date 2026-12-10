# Bio404L

[Published individual notebook](https://ethandoan0517.github.io/Bio404L/)

## Cacao semester project

[Verified results and figures](https://ethandoan0517.github.io/Bio404L/projects/Semester-Project/) · [Cacao scripts, inputs and run order](projects/Semester-Project/README.md) · [Six guided-lab sources](guided-labs/).

## Earlier course labs

Catch-up work: [prior-lab audit](weekly-notes/lab-catch-up-2026-11-02.qmd),
[October 5 DGE lab](guided-labs/diff-gene-expression.qmd), and
[October 19 DGE follow-up](guided-labs/dge-wrap-up-viz.qmd).

Open `labnotebook.Rproj` in this Git checkout (`github-publish`). The older
`Biol404_504_LabNotebook` directory is preserved separately and has no Git metadata.
Use R 4.4.2, which has the verified Bioconductor packages. R 4.6.1 uses a different
library. Run `quarto render` from this directory to rebuild the site in `docs/`.

AI-generated code is marked in its file headers. `scripts/dge_follow_up.R` verifies
and reuses the completed October 19 model, then exports real follow-up results.
The original fit is retained in the local October 19 output directory identified
by that script; raw biological files and large fitted objects are not in Git.
`scripts/dge_base_analysis.R` provides an optional rebuild from the original
Salmon files. Configure `DROSOPHILA_DATA_DIR`, `DROSOPHILA_MAPPING_FILE`, and
`DROSOPHILA_BASE_RESULTS` if inputs are stored elsewhere. The November 2 catch-up
reused the verified fit rather than rerunning the base analysis.

The November 2 catch-up record covers the earlier fruit-fly labs. The separate cacao project above records the final 20-library comparison.
Student answers, hypotheses, poster text, and interpretations must be written
and reviewed by the students, consistent with the course AI policy.
