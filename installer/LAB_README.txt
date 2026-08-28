COLOC Pipeline — Lab Quick Start
================================

What it does
------------
Measures GFP (AR-V7) vs partner-channel (MED1 / RNAPOLII / PLA) foci
colocalization per nucleus, with a Monte Carlo null test. This app is a
front end over the exact same analysis pipeline the lab has always run —
the numbers are identical to a command-line run.

Install
-------
Windows:  run the COLOC-Pipeline-Setup-*.exe installer. If Windows
          SmartScreen shows "Windows protected your PC", click
          "More info" then "Run anyway" (the app is not code-signed).

macOS:    open the .dmg and drag "COLOC Pipeline" into Applications.
          FIRST LAUNCH ONLY: right-click (or Control-click) the app and
          choose "Open", then "Open" again in the dialog. A normal
          double-click is blocked by Gatekeeper because the app is not
          code-signed. This is only needed once.

Use
---
1. DATA folder: pick the folder that contains the assay folders
   (MED1_IF / RNAPOLII_IF / PLA, each with rep1/rep2/rep3 inside).
2. Results folder: where run folders are written
   (default: Documents\COLOC Results).
3. Assay: "All populated assays" runs everything found; or pick one.
4. Analysis: "MOC only" (default, faster) or "Full analysis + viewer"
   (all metrics, representative panels, and the interactive HTML viewer).
5. Run analysis. The bar and log show progress; the randomization step is
   the long one. Cancel stops everything; partial runs stay on disk and
   never affect a new run (each run gets its own timestamped folder).
6. When done: "Open results folder" shows 00_RESULTS (figures + Excel
   workbook per condition); "Open viewer" (full analysis only) opens the
   interactive viewer in your browser.

Where things land
-----------------
Each run creates results\YYMMDD_HHMMSS_<assays>\ containing 00_RESULTS\
(the headline figures and workbooks), run_log.txt (the complete record),
run_summary.txt, and one working folder per assay. Every run folder is
self-contained and safe to zip or copy.

If something goes wrong
-----------------------
The log window shows the failure; the run folder's run_log.txt has the
full detail. Common causes: a DATA folder without the expected subfolder
layout, or overlay exports whose filenames don't match the configured
suffixes (the log names the exact files it looked for).
