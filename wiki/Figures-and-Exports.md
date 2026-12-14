# Figures and exports

## Plot export

Each plot has a toolbar (visible on hover). The camera icon saves the plot as SVG or PNG. **Figure settings → Export size** in the header sets the size of exported figures; the same choice is in the preview window, which redraws the figure as the size is changed.

| Export size | What is exported |
|---|---|
| As shown on screen (default) | The figure as laid out in the browser window. Its type is sized for the screen, so placed in a column of a page the type becomes small and the plot large. |
| Print size | The figure laid out again at its size on the page, in millimetres, with the type in points (6 to 12 pt; 8 pt by default). Markers, line widths, error-bar caps and margins follow the type size. |
| Screen proportions (pixels) | Fixed shapes with screen type: single column 4:3 or 1:1, double column 7:4 or wide. |

Print sizes:

| Choice | Size |
|---|---|
| Panel fitted to the data | Width from the number of bars, boxes or violins (9 mm each up to 6, 7 mm up to 12, 5.5 mm beyond); plot 38 mm high, more when significance marks need it. Figures of other kinds are given the single-column size. |
| Single column, 1.5 columns, double column | 85, 114 or 174 mm wide |
| Custom | Width and height in millimetres; an empty height is set automatically |

SVG files at print size state their width and height in millimetres, and PNG files (300 or 600 dpi) record their resolution, so both are placed at that size in Illustrator, Inkscape, Word or PowerPoint. A figure with a label for every row (a heatmap of many genes) keeps one label height per row and can be taller than a page; the preview says so.

## Typeface, axes and significance marks

All text is set in Arial, on screen and in exports. **Figure settings → Axes** chooses between grid lines and axis lines with tick marks and no grid. **Figure settings → Significance** chooses how a significant comparison is marked: a straight line over the two groups (default) or a line with a tick at each end. Marks are stacked one label height apart, so labels do not run into the mark above on a short plot or at a large type size.

## Type size

| Setting | Scale | Use |
|---|---|---|
| Screen fonts | 1× | On-screen analysis |
| Paper fonts | 1.5× | Journal figures |
| Poster fonts | 2× | Posters and slides |

The scale applies on screen and to exports as shown or in screen proportions. A print-size export sets its type in points and is not changed by this setting.

## Layout

Every plot passes through a layout step that enlarges margins to fit titles, legends, annotations and tick labels at the current type size. If margins would reduce the plotting area below 160 pixels, the figure grows instead.

Axis tick labels are controlled from the header:

| Control | Options |
|---|---|
| Orientation | auto, horizontal, 45°, vertical. Auto uses horizontal labels when they fit, wraps them onto up to three lines, and otherwise angles them. |
| Label size | auto, or a fixed size from 8 to 16 (scaled by the type-size setting) |
| Long labels | wrap (default), full length, or shortened. Wrap and full length never cut a label off; the margin grows instead. Shortened labels keep the start and the distinguishing end (for example `Mouse_skin…PMR_1_count`), and the full name remains in the hover text. |

## Caption files

Saving a figure from a plot's camera button also saves `<name>_caption.txt` when **caption file** is ticked in the Save figure window (it is by default; the choice is saved with the session). The caption is a draft, written from three sources:

| Source | What it contributes |
|---|---|
| The figure as drawn | Title, axis titles, legend entries, colour-scale title; a statement when the axes are swapped |
| The data and settings | Dataset name, number of genes after filtering, samples included, grouping factor; for plots of the Differential Expression tab, the contrast and the call rule |
| The application's notes for that figure | The text shown under the plot (what the symbols mean, what was tested, warnings); instructions for using the interface are left out |

The PCA, volcano, MA, heatmap, pattern and enrichment plots get the same sentences as the summary figure. The caption starts "Figure X." and ends with the benchsiDE version. Read it against the figure before use: it describes what was drawn, and it cannot know why you drew it. The summary figure, the panel figure and the module heatmap write their own, fuller captions.

Your browser may ask once for permission to download more than one file from the page.

## Colour bars and proportions at print size

In a print-size export a colour bar is one line of type wide and at most 12 lines long (32 mm at 8 pt), placed at the top of the plot; on screen it runs the height of the plot. Drawings with one scale for both axes (the co-expression network, Venn diagrams) are given a plot area with the proportions of the drawing, so they fill the width chosen.

## Swapped axes

Every figure with two axes has a **Swap axes** button in its mode bar (beside the save and data buttons). It draws the figure with the horizontal and vertical axes exchanged, so a figure that is tall because it lists many rows (a forest plot of 40 genes, the homology-family dot plot) becomes wide, and a wide one becomes tall. Pressing it again restores the figure.

The exchange is made before the layout step, so margins, label angles, wrapping and the print-size export are fitted to the figure as drawn. Two rules decide the direction of each axis:

- An axis of values keeps its direction: larger values are to the right or upwards.
- An axis that holds a list (groups, samples, genes, gene sets, datasets) keeps its reading order: the item that was first at the top is first at the left, and the reverse.

Bars, boxes and violins change orientation; heatmaps are transposed with their dendrograms; reference lines, significance brackets, error bars and labels placed on the data move with it. Notes placed on the figure as a whole (titles, captions) stay where they are, and a legend laid out in a row is placed above the plot. Clicking a point works as before. The data workbook (below) is always laid out from the figure as designed. The choice is kept per figure and saved with the session.

Figures without two axes (pie charts) are not changed. On figures whose layout is itself the content (Venn diagrams, networks) the exchange mirrors the drawing and has no use.

## Data for re-plotting (Excel / GraphPad Prism)

The **Download data** button in each plot's toolbar saves an Excel workbook of the plotted values:

| Sheet | Content |
|---|---|
| Prism | The data in GraphPad Prism table layout: Column (one column per group, replicate values stacked), Grouped (row titles plus one column per series; heatmaps as a matrix; forest plots with lower and upper limits) or XY (X column and one Y column per series). |
| Sample IDs | For column tables, the sample behind each value, in the same positions |
| All values | Every plotted point with series, label, coordinates and error values |
| Statistics | The tests drawn on the figure (significance marks, enrichment statistics), where the figure has them |
| Genes | The gene behind each value, for gene-set figures (ridgeline, enrichment dot plot) |
| Notes | Figure and axis titles, the Prism table type, import instructions, application version and export time |

In Prism, create a table of the stated type and paste or import the Prism sheet with the first row as column titles. The Prism sheet contains individual values rather than means, so that Prism computes its own summaries. Exports give full pathway and group names, also where the figure shows them shortened or wrapped.

## Composite figures

| Export | Location | Content |
|---|---|---|
| Autopilot | Header | One figure per question about a declared comparison, as a PowerPoint file with movable panels and an archive with tables, captions and a decision log; see [Autopilot](Autopilot.md) |
| Summary figure | Header | Four panels with a caption file: PCA, volcano or MA plot, heatmap as currently drawn, and the enrichment dot plot when a current over-representation or GSEA result is on screen, otherwise the expression patterns. The caption states what each panel shows and the test used. |
| Panel figure | Gene Explorer, Discovery, Enrichment | One panel per gene with pairwise statistics; caption file |
| Module heatmap | Discovery, Enrichment | All member genes with a module-score strip |

Exported figures contain no interactive elements or on-screen instructions.

## Tables

Most panels offer CSV export of the full underlying table, not only the rows displayed; the enrichment results table is also available as an Excel workbook. Text that contains commas or quotes is quoted, so names with commas do not shift columns. After the samples, groups or DE contrast change, the export of a result that needs a **Run** click is refused until the analysis is run again.

## Preview before saving

The camera button on a plot opens a preview of the figure as it will be saved, with its size, its size, a choice of SVG (vector; recommended for publication) or PNG (rendered at 3× as shown, or at 300 or 600 dpi at print size), the export size, and the file name. **Save** writes the file; **Close** or **Esc** cancels. Composite exports (module heatmap, gene panels, summary figure) are previewed the same way, and their caption file is written only when you save. To save without the preview, untick **Figure settings → Preview**.
