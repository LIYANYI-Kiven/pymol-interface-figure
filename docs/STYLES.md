# Styles

A style is a serialised `StyleConfig`. It has no biological data in it — only
colours, geometry, typography and output settings. Presets live in `styles/`
and can be regenerated with `python examples/build_styles.py`.

## Bundled presets

| File | Description |
|---|---|
| `fig8b_pastel.json` | Pink/blue pastel overview + inset journal layout |
| `typed_bonds.json` | Only typed pairs, coloured dashed bonds |
| `all_contacts.json` | Every contact residue labelled, no bond types |
| `journal_classic.json` | Stronger colours and lower context opacity |
| `clean_white.json` | Light, airy, no pair table |
| `dark_slides.json` | Dark background, bright chains, no pair table |
| `gray_print.json` | Greyscale palette; bond classes differ by tone |
| `domain_annotated.json` | Typed bonds, region annotations in captions, cropped overview |
| `plain_labels.json` | All contact residues, no bond dashes, thin-stroke labels |
| `enlarged_overview.json` | Larger overview render with automatic crop-to-content |
| `refined_contacts.json` | Five-class bond key, thin stroked labels, cropped overview |
| `partner_annotated.json` | Refined key sized for per-panel partner annotation |

## Field reference (selected)

### Colour fields
`bait`, `partner`, `bait_pale`, `partner_pale`, `bait_ghost`,
`partner_ghost`, `bait_ink`, `partner_ink`, `salt`, `polar`,
`hbond`, `polar_o`, `hydrophobic`, `vdw`, `clash`, `other`,
`background`, `text`, `muted`.
All are hex strings such as `#DB8FAC`. `polar` is the legacy three-class
colour; refined figures colour `hbond`, `polar_o` and `vdw` separately.

- `bond_widths`: dash width per class. Falls back to `other` for unknown keys.
- `core_kinds`: classes whose residues receive a thick core stick in the inset;
  defaults to `salt`, `polar`, `hbond`, `polar_o`.

### Rendering fields
- `context_opacity` (0–1): opacity of the background cartoon composited under
  the sticks. Lower values make the context fainter.
- `cartoon_transparency`: PyMOL cartoon transparency.
- `stick_radius`, `core_stick_radius`: stick thickness for ordinary and
  typed-core residues.
- `ambient`, `direct`, `specular`, `reflect`: PyMOL lighting. Keep
  `ray_shadow: false` and `depth_cue: false` to avoid dark halos.
- `antialias`: 4 is sufficient at 600 dpi.
- `overview_rotation_y`: rotation of the overview structure.
- `zoom_margin`: inset zoom padding.
- `box_padding`: overview box padding in pixels.

### Layout fields
- `overview_wh`: `[width, height]` of the overview render.
- `inset_wh`: `[width, height]` of each magnified panel.
- `list_width`: width of the right-hand pair table.
- `dpi`: output DPI (600 recommended).
- `show_bonds`, `show_labels`, `show_overview`, `show_pair_table`,
  `show_legend`: toggle individual layers.
- `typed_only`: global restriction to typed pairs.
- `region_colors`: map region IDs to hex accent colours for their frames.
- `font_title`, `font_caption`, `font_label`, `font_legend`, `font_key`,
  `font_pair`: font sizes in pixels at the declared DPI.
- `prefix`, `title`: output filename stem and figure title. `title` accepts
  `{complex_name}`, `{bait_name}` and `{partner_name}` placeholders.
- `label_style`: `boxed` (opaque rounded box, default) or `stroked` (text with
  a thin background-coloured outline, no box). Use `stroked` for dense
  interfaces where boxes hide the structure; pair it with a smaller
  `font_label` (e.g. 17).
- `label_stroke_width`: outline thickness in pixels for `stroked` labels.
- `overview_auto_crop`: crop the overview to the molecule's real pixel extent
  and rescale. This is the reliable way to enlarge a structure when a saved
  PSE locks the camera and `cmd.zoom()` is a no-op in headless `-cq` mode.
  Dashed region boxes are remapped by the same transform.
- `overview_crop`: alternative explicit crop as normalised `[x0,y0,x1,y1]`;
  takes precedence over `overview_auto_crop`.
- `overview_crop_margin`: fractional padding kept around the detected extent.
- `legend_bonds`: which bond classes appear in the legend (default salt,
  polar, hydrophobic; the `refined_contacts` preset uses salt, hbond, vdw,
  polar_o, hydrophobic). Swatch colours are read from `style.<kind>`, never
  hardcoded in caption text. The in-panel key wraps automatically onto extra
  rows, and the pair list stops above it.
- `legend_labels`: override display names, e.g. `{"polar": "Polar contact (red)"}`.

## Writing a new style

Copy a preset and change only what you need:

```bash
cp styles/fig8b_pastel.json styles/my_lab_style.json
python - <<'PY'
import json
p = "styles/my_lab_style.json"
d = json.load(open(p))
d.update(name="my_lab_style", prefix="MyLab", context_opacity=0.18,
         bait="#D06A86", partner="#4E86AD")
json.dump(d, open(p, "w"), indent=2)
PY
```

Then reference it from your config:

```json
"style": { "name": "my_lab_style", "prefix": "MyLab", "...": "..." }
```

or load the JSON file and merge it into your config's `style` block.
