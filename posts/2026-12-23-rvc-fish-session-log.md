---
title: "RVC Fish: session log"
date: 2026-12-23
categories: ["RVC Fish", "Coding", "Data management", "Session log"]
---

## Summary
Reviewed the literature on which Caribbean reef fishes eat live coral, and turned it into a species-by-species evidence table with page references.

### Survey data and field template
Added the first two cleaned survey datasets, checked one against the original field sheets, and corrected and extended the lab's fish survey template.

## What changed
- Built a table of published evidence for coral feeding, transcribed from 16 papers. Each entry records the study, location, method and page number.
- Summarized it by species, showing how many independent datasets found each fish eating coral and how many of those are from Florida.
- Added the dataset counts to the shared species table.
- Added an "Evidence by species" section to the project guide.
- Indexed 85 papers by topic, region and DOI.
- Updated the README and the guide's home page to describe the coral-feeding evidence and the current status, so collaborators can pull an up-to-date copy.

### Survey data and field template
- Cleaned two survey datasets with one script each and joined them to the shared species table: restoration monitoring from 2018–2019 and outplant density surveys from 2023.
- Compared the 2018–2019 data with the scanned field sheets. Clear typing errors were corrected, and faint or unclear records were listed for a person to check on paper.
- Added underwater visibility and depth from the field sheets, and flagged surveys where the diver could not see the full survey radius.
- Read the published visual census protocols and summarized how the lab's surveys compare.
- Corrected the field template: mismatched guilds for two razorfishes, a species drop-down that broke the formulas, and typos.
- Extended the template with diver number, notes, scientific family, more species, entries for unidentified fish, parrotfish feeding types, more corallivores with references, length–weight values, and warnings for likely entry errors.
- Added parrotfish feeding types (Adam et al. 2018) and an alternative guild for blue parrotfish to the shared species table.

## Decisions
- Only observed feeding and gut contents count as evidence. Papers reporting the same data count once.
- The evidence sits beside the trophic guilds and published corallivore lists, and changes neither.
- Paper PDFs added from now on stay out of the repository.

### Survey data and field template
- Survey radius is assumed to be 7.5 m throughout, because it was not recorded.
- Where two divers surveyed, they are assumed to have covered separate cylinders and counted different fish. Surveys are compared by density, not raw counts.
- Clear differences follow the field sheet; unclear ones keep the typed value.
- An older coarse guild scheme was retired in favor of the published guilds.

## Next steps
- Find a published diet source for blue parrotfish.
- Agree on the guild confidence thresholds.
- Write one cleaning script per survey dataset, then combine them.

### Survey data and field template
- Check the unclear records against the paper sheets.
- Test the template in Excel and share it.
- Clean the remaining survey datasets, then combine them.
