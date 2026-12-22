---
title: "RVC Fish: session log"
date: 2026-12-22
categories: ["RVC Fish", "Coding", "Data management", "Session log"]
---

## Summary
Set up a new private repository to bring the lab's reef fish visual census surveys from several coral restoration projects into one consistent format, and built its first product: a shared species table with names, trophic guilds and coral-feeding status, documented in a short guide.

## What changed
- Copied the original survey files into the repository unedited, with a note on where each came from. All fixes will happen in scripts, never in the raw files.
- Built a shared species table (137 fish names) that every survey dataset will be joined to. It gives current accepted scientific names (WoRMS), NOAA NCRMP species codes and length-weight coefficients, and trophic guilds.
- Trophic guilds come from Parravicini et al. 2020 (PLOS Biology), rebuilt from their published files. Each guild is rated high, moderate or low confidence from the amount of gut-content data behind it.
- Where another published diet study gives better evidence, an alternative guild is recorded beside Parravicini's with its reference: rock beauty as a sponge feeder (Randall & Hartman 1968) and banded butterflyfish as a worm feeder (Liedke et al. 2016).
- Compared how papers define "corallivore". Parravicini's guild covers any cnidarian feeder (zoanthids, gorgonians, fire coral); Cole et al. 2008, Rotjan & Lewis 2008 and Rice et al. 2019 mean feeding on live (mostly stony) coral. Added live-coral columns from the Caribbean species lists in Cole and in Rotjan & Lewis, transcribed with page numbers.
- Updated the ocean surgeonfish to *Acanthurus tractus* (Bernal & Rocha 2011), keeping the older name for matching to NOAA data.
- Flagged an Indo-Pacific damselfish record as a likely misidentification.
- Wrote a Quarto guide covering data sources, the species table, definitions, decisions and references, with links to every paper and to each species' WoRMS page, plus instructions for collaborators new to GitHub.

## Decisions
- Parravicini's guild assignments are never edited; weak ones are flagged and better-supported alternatives sit beside them.
- Guild definitions and corrections must come from published literature, quoted with page numbers.
- Both meanings of "corallivore" are kept as separate columns rather than merged.
- Scientific names follow WoRMS, with the older name kept for joining to other datasets.

## Next steps
- Get the original author's reasoning on the hand-made guild assignments and the coarse 7-group scheme.
- Find a published diet source for blue parrotfish (the model predicts macroinvertivore, which seems unlikely).
- Agree on the confidence thresholds.
- Write one cleaning script per survey dataset, then combine them.
