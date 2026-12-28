# 5–8 minute team walkthrough

1. Run `Start_Demo.cmd` and confirm that the real PRPN121 project is shown as open in the application status.
2. Search for Feature `2339` in the left panel. Show the synchronized network focus, real query/source-seed spectra, and the two real structure cards. Drag a box across the spectrum to zoom, use the wheel, then double-click to reset.
3. Change the network layout, return to `Cytoscape`, adjust Top-K, and restore it to 10 to demonstrate a real network refresh.
4. Select an isolated Feature. Confirm that it appears temporarily and becomes hidden again after returning to a connected Feature.
5. Select `1 Import Data`, then open the `Qualification` tab:
   - choose `Plant + target species (soft)`;
   - type `Orysa satifa`;
   - select the resolved `Oryza sativa` result;
   - show Poales / Poaceae / Oryza, 2,373 reported compounds, and 2,636 occurrence records;
   - explain that the prior can reorder but never exclude candidates, then choose Cancel.
6. Select a Feature with candidates, switch candidates in the ranked table, and demonstrate the working Accept / Reject state changes.
7. Use `File → Save Project As…` to save a copy, then use `4 Export Results` to export the curated table.
8. Use `File → Open Backend Output Folder` and confirm that it opens the outputs restored locally from the demo project.

Close by explaining that the portable package contains the application runtimes, real demo results, and a local species-prior index, while a scientific backend rerun requires the separately managed `PRPN_DB_v26.07.22_candidate` data release and the user's experiment files.
