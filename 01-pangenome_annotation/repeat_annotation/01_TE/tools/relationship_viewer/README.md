# TE haplotype tracks

Open `TE_relationships.html` locally or serve this directory. The standalone page is a snapshot. Rebuild after rerunning the pipeline. It embeds the reference assembly and all sample haplotypes, final BED relationships, decision evidence, source coordinates and the complete matrix.

The ID prefix identifies the anchor's origin (REF or SAMPLE). The detail panel shows the source sample and the reference status (REF, NONREF, or UNKNOWN) separately.

Search for a matrix ID or TE name and select a result. The page displays the reference track first, followed by one track per haplotype in its own assembly coordinates. Drag horizontally to pan all tracks; Shift-drag moves only one track. Use the window selector or scroll over a track to zoom. Click a fragment to recenter all tracks on its linked matrix ID. If the fragment has several IDs, use the anchor selector at the top to choose one. Final matrix values appear beside each haplotype. The reference track uses the annotation table for its calls and has no column in the population matrix. Colors and lines use sample, contig and local TE_ID. The last BED column drives navigation only. Shift-wheel zooms a single row. The single-row checkbox also enables independent dragging and zooming. Click the state badge to view the selected matrix evidence. The detail panel retains the original BED record and decision values.

A matrix value of `-1` uses nearby entries with value `1` to locate the neighborhood. Neighbors are found on the source assembly through REF/SAMPLE BED relationships and retained scoring mappings. Score-pass positions come directly from the selected scoring mappings; other linked positions come from the BED relationships. Two flanking anchors on the same target contig provide an interpolated estimate; otherwise the nearest available anchor is shown. These estimates are browsing aids, not exact deletion coordinates. No position is assigned without supporting anchors. Multi-contig relationships currently display the contig with the most linked annotation fragments.

Regenerate after changing results:

```bash
python build.py --run /path/to/results/02_TE --output TE_relationships.html
```
