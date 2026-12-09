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

## Field reference (selected)

### Colour fields
`bait`, `partner`, `bait_pale`, `partner_pale`, `bait_ghost`,
`partner_ghost`, `bait_ink`, `partner_ink`, `salt`, `polar`,
`hydrophobic`, `clash`, `other`, `background`, `text`, `muted`.
All are hex strings such as `#DB8FAC`.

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
- `prefix`, `title`: output filename stem and figure title.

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
