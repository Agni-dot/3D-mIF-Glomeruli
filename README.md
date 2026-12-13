# Serial-section reconstruction in Fiji

Open serial confocal sections in cut order, review their registration using landmarks, apply the selected placements to every channel, and prepare a brightness-matched viewing copy.

## Install

Copy the **three JARs**, one from each numbered folder, into the same Fiji installation’s `plugins` directory. Restart Fiji. The commands appear under **Plugins → Serial Sections**. The Java sources are beside their JARs. The display-threshold macro is also available as an editable `.ijm` file. The workflow uses Fiji with Bio-Formats, 8-bit channels and one time point.

| Folder | Commands and use |
| --- | --- |
| **01. Open** | **Open serial CZI sections** opens one file per physical section. Confirm or edit their order before assembly. Each section must have the same XY dimensions, channel count and voxel calibration. The plugin records the number of optical planes per section. **Open assembled or registered stack** reopens a saved stack. |
| **02. Registration** | **Review section joins (Live Section Alignment)** opens the original assembled stack for manual registration. Select a reference channel and the initial guide depth. Translate or rotate the overlay, or place up to three landmark pairs for a rigid fit. A fourth pair can be reserved for checking. Save the placements as a TSV. **Apply selected placements** takes the original stack and your chosen TSV, resamples all channels once in XY with bilinear interpolation, and writes a registered OME-TIFF. |
| **03. Processing** | On the registered stack at acquired brightness, run **Match brightness and optionally blur**. Tick the channels to process. Each selected channel is matched within each physical section using whole-plane means. Optional Gaussian blur is applied in XY to those same channels after matching. The command writes a new OME-TIFF. **Set channel display thresholds** adjusts each channel’s lower and upper display limits while preserving its pixel values and colour. |

## Using your own placements

The bespoke reviewer starts each join at zero shift and rotation. It reads the image calibration and supports square XY pixels. The guide averages the selected inward plane with its available neighbours. The editor also supports single-plane viewing. Reopen a saved TSV to continue editing.

**Apply selected placements** replays decisions you have already made for each join. It accepts either of these inputs.

- **A reviewer TSV.** One row per adjacent join gives the clockwise angle and translation that maps the later section to the earlier section. The plugin composes the transforms in cut order and calculates a padded canvas. The TSV header records whether translation is in µm or pixels.
- **A fixed-canvas TSV.** Use this for previously selected placements from different registration methods. The first header is `source_width, source_height, canvas_width, canvas_height`, followed by one row of dimensions. The next header is `section, planes, a, b, tx, c, d, ty`, followed by one row per physical section, starting at section 1. **Use tabs between fields.** Each row maps a zero-based output pixel centre to a native source pixel centre using `source_x = a*x + b*y + tx` and `source_y = c*x + d*y + ty`.

The registration and matching dialogs prefill section lengths when they are available from the loader or a workflow OME-TIFF opened with **Open assembled or registered stack**. Otherwise enter the plane count of each physical section in cut order. Counts must sum to the stack’s Z dimension. For brightness matching, the brightest plane mean within each section and channel is the reference. Zero-mean planes remain zero. Intensities are rounded and clipped to 8 bits before optional smoothing.
