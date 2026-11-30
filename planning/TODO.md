# Open questions — need thinking, not code

Questions where the code is easy and the hard part is deciding **what users
expect**. Each one needs a decision (ideally after asking a few users) before
anyone writes code. This is not the feature wish list
(`feature-candidates/`), not half-built work (`unfinished/`), and not the
refactor/decided-against record (`PLAN.md`). When a question is decided,
record the decision where the code will cite it and remove it here.

---

## WAXS Peak Fit: should loading a file replace the current peaks with the file's stored ones?

*Raised 30-11-2026 while planning the Series walker
(`series-walker/README.md` §2, §7 Q5).*

**Today.** `WAXSPeakFitPanel.set_data` calls `_try_load_stored_results`: when
the file already holds `entry/waxs_peakfit_results`, its peaks and Q range
replace whatever is set up in the panel. This happens on every load path:
Data Selector, Open…, drag-and-drop.

**Why it is a question.** The other fitting tools keep the current setup when
new data arrive; the next fit starts from what is on screen. WAXS alone
switches to the file's own previous answer. That helps when *reviewing* a
fitted file. It gets in the way when *re-analysing*. Example: a user fits one
Q range with one peak set, stores, then wants to analyse a different Q range
with different peaks. Every file they open brings back the old peak set and
overwrites their new setup.

**Already decided for the Series walker** (Jan, 30-11-2026): a series run
always refits with the current tool setup and overwrites the stored results
when Store is selected. The walker suppresses the stored-peak load. What is
open is the **plain single-file load**.

**Options to think through.**
1. Keep as is: stored peaks win on load.
2. Never auto-restore. Add an explicit "Load stored peaks from file" button,
   like *Load Setup from File…* in the other tools. This is consistent with
   them.
3. Ask on load when the file has stored peaks *and* the panel already has a
   peak setup ("Use stored peaks / Keep current setup").
4. A remembered preference (checkbox "Restore stored peaks on load").

**Related, found while building the Series drawer.** `plot_data` also moves
the Q cursors to the full data range on every load, unlike the other tools,
which keep the current Q range. The stored-peak restore had been hiding it:
it puts the stored Q range back. A Series run keeps the current Q range (see
`WAXSPeakFitPanel.series_load`). Whatever is decided for the peaks should
probably decide the Q range too.

**Things to check before deciding.** What Igor Irena's WAXS tool did; how
users actually use stored peaks (review, or as a starting point); whether the
known stored-results background bug (`fit-runner/README.md`, "Remaining"
item 2) changes the picture.
