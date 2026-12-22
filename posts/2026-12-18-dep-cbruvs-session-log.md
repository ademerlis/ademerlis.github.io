---
title: "DEP CBRUVS: session log"
date: 2026-12-18
categories: ["DEP CBRUVS", "Coding", "Meta-analysis", "Session log"]
---

## Summary
Continued preparing the data for the next version of the combined predation index (PPI), which pools
coral-outplant predation records from many restoration studies. Today's work finished one study's data:
two of its sub-experiments were tidied, and a coral size experiment that had been missing was found and
added. The list of open decisions and data requests was brought up to date.

## What changed
- Tidied the three parts of one density study in R: the 12-month monitoring, the short-term thesis
  data and the coral size experiment. Each part has one script that runs from the raw files, a plain
  CSV for analysis and a workbook for viewing.
- Found the data for a coral size experiment (clusters of 1, 3, 5 or 9 corals at two reefs) that had
  been listed as missing. It was checked against the thesis and the field sheets, then tidied and
  scored with the same predation rules as the other studies.
- Corrected the explanation for why a final report's survival table differs from the data file: the
  table divides by the same total at every site, so it counts unmonitored plots as dead.
- Read two theses to settle questions that would otherwise have gone to data owners, and checked the
  outplant logs for coral source and outplant dates.
- Updated the PPI to-do list and the list of data requests to data owners (who to ask, what to ask,
  and the default used until an answer arrives).

## Decisions
- An ambiguous position label in the thesis data is read as the missing left-hand position.
- One coral entered twice with conflicting values at one survey is not scored at that survey.
- The size experiment goes into the PPI with all cluster sizes. Cluster size is a design variable,
  not a protection treatment.
- No data request blocks the next PPI build. Each has a default (usually "leave it out" or "keep as
  recorded"), and the affected rows are flagged.

## Next steps
- Answer the remaining open decisions that change PPI values.
- Review the rebuilt tidy data for all PPI studies, then commit it so the new PPI is built from a
  committed state.
- Build PPI v4 from the new tidy files, compare it with v3 study by study, then rerun the GLMM,
  the sensitivity runs and the map reports.
- Send the data requests.
