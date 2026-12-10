"""End-to-end figure pipeline.

The pipeline is deliberately data-agnostic: chain IDs, residue ranges, colours,
labels and export names all come from :class:`FigureConfig`. No biological
project data is embedded in this module.
"""
from __future__ import annotations
from typing import Dict, List, Optional, Sequence, Tuple
from xml.sax.saxutils import escape
import os

import numpy as np


def _hex_rgb(value: str) -> Tuple[float, float, float]:
    from .config import _hx
    return _hx(value)


def _init_pymol():
    import pymol
    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd
    return cmd


def _load(cmd, structure: str):
    """Load a .pse/.pdb/.cif structure into an object named 'if_structure'."""
    name = "if_structure"
    cmd.load(structure, name)
    return name


def _reslist(residues: Sequence[int]) -> str:
    if not residues:
        return "none"
    values = sorted(set(int(v) for v in residues))
    out, start, prev = [], values[0], values[0]
    for v in values[1:]:
        if v == prev + 1:
            prev = v
        else:
            out.append(str(start) if start == prev else f"{start}-{prev}")
            start = prev = v
    out.append(str(start) if start == prev else f"{start}-{prev}")
    return "+".join(out)


def _apply_style(cmd, style):
    for key, rgb in style.pymol_colours().items():
        cmd.set_color(key, list(rgb))
    cmd.set_color("IF_BG", list(_hex_rgb(style.background)))
    cmd.bg_color("IF_BG")
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", style.antialias)
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadow", 1 if style.ray_shadow else 0)
    cmd.set("ambient", style.ambient)
    cmd.set("direct", style.direct)
    cmd.set("specular", style.specular)
    cmd.set("reflect", style.reflect)
    cmd.set("two_sided_lighting", 1)
    cmd.set("depth_cue", 1 if style.depth_cue else 0)
    cmd.set("stick_radius", style.stick_radius)


def _font(size, bold=True):
    from PIL import ImageFont
    try:
        return ImageFont.truetype("arialbd.ttf" if bold else "arial.ttf", size)
    except Exception:
        return ImageFont.load_default()


def _atom_xyz(cmd, chain: str, resi: int, atom: str):
    model = cmd.get_model(f"chain {chain} and resi {resi} and name {atom}")
    return model.atom[0].coord if model.atom else None


_BOND_LABELS = {
    "salt": "Salt bridge", "polar": "Polar contact",
    "hbond": "Hydrogen bond", "polar_o": "Polar (other)",
    "hydrophobic": "Hydrophobic", "vdw": "van der Waals",
    "clash": "Clash", "other": "Other contact",
}


def expand_meta(text: str, meta) -> str:
    """Replace {complex_name}, {bait_name} and {partner_name} in title text."""
    return (str(text)
            .replace("{complex_name}", meta.complex_name or "")
            .replace("{bait_name}", meta.bait_name or "")
            .replace("{partner_name}", meta.partner_name or ""))


def legend_items(style) -> List[Tuple[str, Tuple[int, int, int], str]]:
    """Build legend entries directly from style colours.

    The swatch colour is the very value used for dashed bonds, so a caption can
    never claim 'magenta' while the bonds are drawn red.
    """
    out = []
    for kind in style.legend_bonds:
        label = style.legend_labels.get(kind, _BOND_LABELS.get(kind, kind))
        out.append((label, style.bond_colour(kind), kind))
    return out


def caption_lines(config) -> List[str]:
    """Generate the provenance/interpretation caption from user metadata."""
    meta, style = config.meta, config.style
    lines: List[str] = []
    bait_chain = config.regions[0].chain_b if config.regions else "B"
    partner_chain = config.regions[0].chain_a if config.regions else "A"
    bait = meta.display_name("bait", bait_chain)
    partner = meta.display_name("partner", partner_chain)
    descriptors = [d for d in (meta.bait_description, meta.partner_description) if d]
    lines.append(f"Chains: {bait} (bait, {style.bait}) and "
                 f"{partner} (partner, {style.partner})."
                 + (f" {'; '.join(descriptors)}." if descriptors else ""))
    annotations = "; ".join(f"{k} = {v}"
                            for k, v in sorted(meta.region_annotations.items()))
    if annotations:
        lines.append(f"Region annotations: {annotations}.")
    analysis = getattr(config, "analysis", None)
    if meta.contact_cutoff_note:
        lines.append(meta.contact_cutoff_note)
    elif analysis is not None and analysis.classify_from_atoms:
        from .classify import thresholds_from
        th = thresholds_from(analysis.thresholds)
        lines.append(
            f"Interface definition: interchain heavy-atom distance <= "
            f"{style.distance_cutoff:.1f} A; mutually exclusive classes use "
            f"salt <= {th['salt']:.1f} A, H-bond proxy <= {th['hbond']:.1f} A, "
            f"hydrophobic <= {th['hydrophobic']:.1f} A, van der Waals within "
            f"sum(radii)+{th['vdw_tolerance']:.1f} A, other polar <= "
            f"{th['polar_o']:.1f} A; clash < {th['clash']:.1f} A."
        )
        if analysis.hydrogen_proxy_note:
            lines.append(analysis.hydrogen_proxy_note)
    else:
        lines.append(
            f"Interface definition: interchain heavy-atom distance <= "
            f"{style.distance_cutoff:.1f} A; typed bonds use salt <= 4.0 A, "
            f"polar <= 3.5 A and hydrophobic <= 4.5 A."
        )
    if analysis is not None and analysis.region_partition_note:
        lines.append(analysis.region_partition_note)
    if meta.confidence:
        values = ", ".join(f"{k} {v:.2f}" for k, v in sorted(meta.confidence.items()))
        suffix = " The interface is therefore putative." if meta.is_putative() else ""
        lines.append(f"Model confidence: {values}.{suffix}")
    elif meta.caveat:
        lines.append(meta.caveat)
    else:
        lines.append(
            "Model confidence: not supplied; this interface is a computational "
            "prediction and requires experimental validation."
        )
    lines.extend(meta.notes)
    return lines


def wrap_words(text: str, measure, max_width: float,
               max_lines: int = 3) -> List[str]:
    """Greedy word wrap for canvas annotations. ``measure(str) -> pixels``."""
    words = str(text).split()
    if not words:
        return []
    lines: List[str] = []
    cur = words[0]
    for word in words[1:]:
        candidate = f"{cur} {word}"
        if measure(candidate) <= max_width:
            cur = candidate
        else:
            lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    if len(lines) <= max_lines:
        return lines
    kept = lines[:max_lines]
    last = kept[-1]
    while last and measure(last + "...") > max_width:
        last = last[:-1].rstrip()
    kept[-1] = last.rstrip(",") + "..."
    return kept


def _labels(projected, draw, font, image_wh, colour_map,
            label_style: str = "boxed", stroke_width: int = 2):
    """Collision-aware label placement with leader lines.

    ``label_style='boxed'`` draws an opaque rounded box behind each label;
    ``'stroked'`` draws only a thin outline in the background colour, which is
    preferable for dense interfaces where boxes hide the structure.
    """
    placed: List[Tuple[int, int, int, int]] = []
    iw, ih = image_wh

    def overlaps(a, b):
        return not (a[2] < b[0] or a[0] > b[2] or a[3] < b[1] or a[1] > b[3])

    for x, y, text, ink in sorted(projected, key=lambda v: (v[1], v[0])):
        width = int(draw.textlength(text, font=font))
        height = 30
        candidates = []
        for dx, dy in ((18, -36), (18, 8), (-width - 24, -36), (-width - 24, 8),
                       (18, -76), (-width - 24, -76), (18, 48), (-width - 24, 48),
                       (0, -110), (0, 80), (width + 24, -36), (-2 * width - 30, -36)):
            tx = int(max(4, min(iw - width - 10, x + dx)))
            ty = int(max(4, min(ih - height - 8, y + dy)))
            candidates.append((tx, ty))
        chosen = None
        for tx, ty in candidates:
            box = (tx - 4, ty - 3, tx + width + 7, ty + height + 3)
            if all(not overlaps(box, old) for old in placed):
                chosen = (tx, ty, box)
                break
        if chosen is None:
            best = None
            for tx, ty in candidates:
                box = (tx - 4, ty - 3, tx + width + 7, ty + height + 3)
                penalty = sum(1 for old in placed if overlaps(box, old))
                if best is None or penalty < best[0]:
                    best = (penalty, tx, ty, box)
            chosen = (best[1], best[2], best[3])
        tx, ty, box = chosen
        placed.append(box)
        cx, cy = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
        if abs(cx - x) > 12 or abs(cy - y) > 24:
            draw.line([(x, y), (cx, cy)], fill=colour_map.get("leader", (180, 180, 185)), width=1)
        if label_style == "stroked":
            draw.text((tx, ty), text, fill=ink, font=font,
                      stroke_width=stroke_width,
                      stroke_fill=colour_map.get("label_bg", (255, 255, 255)))
        else:
            draw.rounded_rectangle(box, radius=3,
                                   fill=colour_map.get("label_bg", (255, 255, 255)),
                                   outline=colour_map.get("label_edge", (205, 205, 210)),
                                   width=1)
            draw.text((tx, ty), text, fill=ink, font=font)


def render_figure(config, out_dir: str, work_dir: Optional[str] = None,
                  export: Sequence[str] = ("png", "tiff", "pdf", "svg")) -> Dict[str, str]:
    """Render one figure from a FigureConfig. Returns a dict of output paths."""
    from PIL import Image, ImageDraw
    import PIL.Image as PILImage
    from .geometry import (marker_detector, segment_box, dashed_line, dashed_rect,
                           auto_crop_box, remap_box)
    from .data import AtomIndex

    style = config.style
    cmd = _init_pymol()
    model_name = _load(cmd, config.structure)
    _apply_style(cmd, style)
    cmd.hide("everything")
    cmd.show("cartoon", model_name)
    cmd.color_deep("BAIT", f"chain {config.regions[0].chain_b}" if config.regions else model_name)
    cmd.color_deep("PARTNER", f"chain {config.regions[0].chain_a}" if config.regions else model_name)
    cmd.rotate("y", style.overview_rotation_y)
    cmd.zoom(model_name, 1)
    ov_view = cmd.get_view()
    ow, oh = style.overview_wh
    os.makedirs(out_dir, exist_ok=True)
    work = work_dir or os.path.join(out_dir, "_work")
    os.makedirs(work, exist_ok=True)
    ov_path = os.path.join(work, "overview.png")
    cmd.png(ov_path, width=ow, height=oh, dpi=style.dpi, ray=1)

    atoms = AtomIndex.from_pymol(cmd, model_name)
    iw, ih = style.inset_wh
    mk = os.path.join(work, "marker.png")
    detect_red = marker_detector(cmd, mk, (iw, ih), "red", hide_selection=model_name,
                                 dpi=300)
    detect_green = marker_detector(cmd, mk, (iw, ih), "green", hide_selection=model_name,
                                   dpi=300)
    detect_red_ov = marker_detector(cmd, mk, (ow, oh), "red", hide_selection=model_name,
                                    dpi=300)
    detect_green_ov = marker_detector(cmd, mk, (ow, oh), "green", hide_selection=model_name,
                                      dpi=300)

    # Prepare per-region data -------------------------------------------------
    region_data = []
    for region in config.regions:
        subset = [c for c in _rows_for_region(config, region)]
        if region.typed_only or style.typed_only:
            subset = [c for c in subset if c.kind != "other"]
        links = _best_links(subset)
        bait_res = sorted({c.bait_resi for c in links})
        partner_res = sorted({c.partner_resi for c in links})
        if not region.typed_only:
            bait_res = sorted({c.bait_resi for c in subset})
            partner_res = sorted(set().union(*[
                {c.partner_resi for c in subset if c.bait_resi == b} for b in bait_res
            ])) if bait_res else []
        bsel = f"chain {region.chain_b} and resi {_reslist(bait_res)}"
        asel = f"chain {region.chain_a} and resi {_reslist(partner_res)}"
        allsel = f"({bsel}) or ({asel})" if bait_res or partner_res else bsel

        # bounding box on overview
        pts = []
        for c in links:
            a = _atom_xyz(cmd, region.chain_b, c.bait_resi, c.bait_atom)
            b = _atom_xyz(cmd, region.chain_a, c.partner_resi, c.partner_atom)
            if a is not None:
                p = detect_red_ov(a)
                if p:
                    pts.append(p)
            if b is not None:
                p = detect_green_ov(b)
                if p:
                    pts.append(p)
        box = segment_box(pts, style.box_padding, (ow, oh))
        cmd.set_view(ov_view)
        region_data.append(dict(region=region, links=links,
                                bait_res=bait_res, partner_res=partner_res,
                                bsel=bsel, asel=asel, allsel=allsel, box=box))

    # Render each inset -------------------------------------------------------
    f_cap = _font(style.font_caption)
    f_lab = _font(style.font_label)
    f_head = _font(25)
    f_note = _font(18, bold=False)
    f_pair = _font(style.font_pair)
    insets: List[Image.Image] = []

    for rd in region_data:
        region = rd["region"]
        allsel, bsel, asel = rd["allsel"], rd["bsel"], rd["asel"]
        cmd.hide("everything")
        cmd.show("cartoon", model_name)
        cmd.color_deep("BAIT_GHOST", f"chain {region.chain_b}")
        cmd.color_deep("PARTNER_GHOST", f"chain {region.chain_a}")
        cmd.set("cartoon_transparency", style.cartoon_transparency, model_name)
        cmd.zoom(allsel, style.zoom_margin)
        ctx_path = os.path.join(work, f"ctx_{region.id}.png")
        cmd.png(ctx_path, width=iw, height=ih, dpi=style.dpi, ray=1)

        cmd.hide("everything")
        cmd.color_deep("BAIT_PALE", f"chain {region.chain_b}")
        cmd.color_deep("PARTNER_PALE", f"chain {region.chain_a}")
        if rd["bait_res"] or rd["partner_res"]:
            cmd.show("sticks", allsel)
            cmd.set("stick_radius", style.stick_radius, allsel)
        core_b = {c.bait_resi for c in rd["links"] if c.kind in style.core_kinds}
        core_a = {c.partner_resi for c in rd["links"] if c.kind in style.core_kinds}
        if core_b:
            sel = f"chain {region.chain_b} and resi {_reslist(sorted(core_b))}"
            cmd.color_deep("BAIT", sel)
            cmd.set("stick_radius", style.core_stick_radius, sel)
        if core_a:
            sel = f"chain {region.chain_a} and resi {_reslist(sorted(core_a))}"
            cmd.color_deep("PARTNER", sel)
            cmd.set("stick_radius", style.core_stick_radius, sel)
        cmd.zoom(allsel, style.zoom_margin)
        st_view = cmd.get_view()

        # project bond endpoints
        link_px = []
        if style.show_bonds:
            for c in rd["links"]:
                a = _atom_xyz(cmd, region.chain_b, c.bait_resi, c.bait_atom)
                b = _atom_xyz(cmd, region.chain_a, c.partner_resi, c.partner_atom)
                pa = detect_red(a) if a is not None else None
                pb = detect_green(b) if b is not None else None
                cmd.set_view(st_view)
                if pa and pb:
                    link_px.append((pa, pb, c))

        projected = []
        if style.show_labels:
            for resi in rd["bait_res"]:
                xyz = _atom_xyz(cmd, region.chain_b, resi, "CA")
                if xyz is None:
                    continue
                pos = detect_red(xyz)
                cmd.set_view(st_view)
                if pos:
                    projected.append((pos[0], pos[1], f"{atoms.resname(region.chain_b, resi)}{resi}",
                                      style.ink("bait_ink")))
            for resi in rd["partner_res"]:
                xyz = _atom_xyz(cmd, region.chain_a, resi, "CA")
                if xyz is None:
                    continue
                pos = detect_green(xyz)
                cmd.set_view(st_view)
                if pos:
                    projected.append((pos[0], pos[1], f"{atoms.resname(region.chain_a, resi)}{resi}",
                                      style.ink("partner_ink")))

        cmd.set_view(st_view)
        if rd["bait_res"] or rd["partner_res"]:
            cmd.show("sticks", allsel)
        st_path = os.path.join(work, f"sticks_{region.id}.png")
        cmd.png(st_path, width=iw, height=ih, dpi=style.dpi, ray=1)

        ctx = np.array(PILImage.open(ctx_path).convert("RGB")).astype(np.float32)
        st = np.array(PILImage.open(st_path).convert("RGB")).astype(np.float32)
        comp = ctx * style.context_opacity + 255.0 * (1 - style.context_opacity)
        mask = st.min(axis=2) < 250
        comp[mask] = st[mask]
        img = Image.fromarray(np.clip(comp, 0, 255).astype(np.uint8))
        draw = ImageDraw.Draw(img)

        for pa, pb, c in link_px:
            dashed_line(draw, pa, pb, style.bond_colour(c.kind),
                        width=style.bond_width(c.kind))

        colour_map = {"leader": (180, 180, 185), "label_bg": tuple(style.ink("background")),
                      "label_edge": (205, 205, 210)}
        _labels(projected, draw, f_lab, (iw, ih), colour_map,
                label_style=style.label_style,
                stroke_width=style.label_stroke_width)

        analysis = getattr(config, "analysis", None)
        annotation = config.meta.region_annotations.get(region.id, "")
        cap = f"{region.id}  {annotation or region.label} ({region.lo}-{region.hi})"
        if rd["links"]:
            cap += f"  |  {len(rd['links'])} pairs"
        draw.rounded_rectangle([14, 12, 900, 72], radius=6,
                               fill=tuple(style.ink("background")),
                               outline=_region_ink(style, region.id),
                               width=3)
        draw.text((28, 20), cap, fill=style.ink("text"), font=f_cap)

        # Partner-side annotation: which partner residues engage this panel.
        # Declared panels describe the bait chain only; the partner may have
        # many more native clusters, so it is reported per panel instead of
        # being forced into the same partition.
        if (analysis is not None and analysis.partner_annotation
                and rd["partner_res"]):
            p_text = (f"{analysis.partner_annotation_label} "
                      f"({len(rd['partner_res'])}): "
                      f"{_reslist(rd['partner_res'])}")
            f_p = _font(getattr(analysis, "partner_annotation_font", 19), False)
            lines = wrap_words(p_text, lambda s: draw.textlength(s, font=f_p),
                               iw - 60, max_lines=3)
            box_h = 16 + max(1, len(lines)) * 27
            draw.rounded_rectangle([14, 80, iw - 14, 80 + box_h], radius=5,
                                   fill=tuple(style.ink("background")),
                                   outline=style.ink("partner_ink"), width=2)
            for j, line in enumerate(lines):
                draw.text((24, 90 + j * 27), line,
                          fill=style.ink("partner_ink"), font=f_p)

        board = Image.new("RGB", (iw + style.list_width, ih), style.ink("background"))
        board.paste(img, (0, 0))
        bd = ImageDraw.Draw(board)

        # Bond key inside the side table. Wrap it onto several rows when a
        # refined taxonomy has more classes than the table width can hold,
        # and keep the pair list strictly above it.
        key_rows: List[List[Tuple[str, tuple, str]]] = []
        cur_row: List[Tuple[str, tuple, str]] = []
        row_w = 0
        for item in legend_items(style):
            need = int(bd.textlength(item[0], font=f_note)) + 66
            if cur_row and row_w + need > style.list_width - 28:
                key_rows.append(cur_row)
                cur_row, row_w = [], 0
            cur_row.append(item)
            row_w += need
        if cur_row:
            key_rows.append(cur_row)
        key_top = ih - 16 - len(key_rows) * 30

        def short(chain, resi):
            return (atoms.resname(chain, resi)[:3].upper() or "X") + str(resi)

        if style.show_pair_table and rd["links"]:
            links = rd["links"]
            ncols = max(1, min(4, int(getattr(analysis, "pair_table_columns", 2))))
            col_w = (style.list_width - 24 - (ncols - 1) * 6) // ncols
            n_per = (len(links) + ncols - 1) // ncols
            for col in range(ncols):
                chunk = links[col * n_per:(col + 1) * n_per]
                if not chunk:
                    continue
                x0 = iw + 6 + col * (col_w + 6)
                bd.rounded_rectangle([x0, 14, x0 + col_w - 6, 62], radius=6,
                                     fill=style.ink("muted"))
                head_text = f"Pairs ({len(links)}) [{col + 1}/{ncols}]"
                head_font = f_head
                if bd.textlength(head_text, font=head_font) > col_w - 18:
                    head_text = f"{len(links)} [{col + 1}/{ncols}]"
                    head_font = f_note
                if bd.textlength(head_text, font=head_font) > col_w - 18:
                    head_text = f"{col + 1}/{ncols}"
                    head_font = f_note
                bd.text((x0 + 10, 22), head_text,
                        fill=style.ink("background"), font=head_font)
                for i, c in enumerate(chunk):
                    cy = 74 + i * 33
                    if cy > key_top - 14:
                        break
                    bd.rounded_rectangle([x0 + 4, cy + 2, x0 + 14, cy + 22],
                                         radius=2, fill=style.bond_colour(c.kind))
                    bd.text((x0 + 22, cy),
                            f"{short(region.chain_b, c.bait_resi)}-{short(region.chain_a, c.partner_resi)}  {c.distance:.2f}",
                            fill=style.ink("text"), font=f_pair)
        for r, items in enumerate(key_rows):
            tx, ly = iw + 18, key_top + r * 30
            for label, col, _kind in items:
                bd.text((tx, ly), label, fill=col, font=f_note)
                tx += int(bd.textlength(label, font=f_note)) + 12
                for x in range(tx, tx + 44, 12):
                    bd.line([(x, ly + 16), (min(x + 7, tx + 44), ly + 16)],
                            fill=col, width=4)
                tx += 54
        insets.append(board)

    cmd.quit()

    # Assembly ----------------------------------------------------------------
    ov = PILImage.open(ov_path).convert("RGB")
    # A saved PSE may lock its camera, making cmd.zoom() a no-op in headless
    # mode. Crop to the molecule's real pixel extent and rescale instead, and
    # apply the identical affine transform to every dashed-box coordinate so
    # the leader lines stay attached to their regions.
    crop_box = None
    if style.overview_crop:
        crop_box = tuple(int(round(v * s))
                         for v, s in zip(style.overview_crop, (ow, oh, ow, oh)))
    elif style.overview_auto_crop:
        crop_box = auto_crop_box(ov, style.overview_crop_margin,
                                 style.ink("background"))
    if crop_box and crop_box[2] > crop_box[0] and crop_box[3] > crop_box[1]:
        ov = ov.crop(crop_box).resize((ow, oh), PILImage.LANCZOS)
        for rd in region_data:
            rd["box"] = remap_box(rd["box"], crop_box, (ow, oh))
    od = ImageDraw.Draw(ov)
    for rd in region_data:
        dashed_rect(od, rd["box"], _region_ink(style, rd["region"].id))

    margin, title_h, gap, gap_col = 60, 100, 42, 70
    n = len(insets)
    inset_col_h = n * ih + (n - 1) * gap
    captions = caption_lines(config) if style.show_legend else []
    cw = margin + ow + gap_col + iw + style.list_width + margin
    # Footer captions wrap to the canvas width; the canvas grows accordingly.
    f_cap2 = _font(style.font_caption, bold=False)
    _probe = Image.new("RGB", (8, 8))
    _pd = ImageDraw.Draw(_probe)
    wrapped_captions: List[str] = []
    for line in captions:
        wrapped_captions.extend(wrap_words(
            line, lambda s: _pd.textlength(s, font=f_cap2),
            cw - 2 * margin, max_lines=8))
    footer_h = (36 + (46 if style.show_legend else 0)
                + len(wrapped_captions) * 38 + 24)
    ch = title_h + margin + max(oh, inset_col_h) + footer_h
    canvas = Image.new("RGB", (cw, ch), style.ink("background"))
    cd = ImageDraw.Draw(canvas)
    ox, oy = margin, title_h + margin
    ix = ox + ow + gap_col
    canvas.paste(ov, (ox, oy))
    for i, rd in enumerate(region_data):
        iy = oy + i * (ih + gap)
        bx0, by0, bx1, by1 = rd["box"]
        cd.line([(ox + bx1, oy + by0), (ix, iy + 4)],
                fill=style.ink("muted"), width=3)
        cd.line([(ox + bx1, oy + by1), (ix, iy + ih - 4)],
                fill=style.ink("muted"), width=3)
    for i, rd in enumerate(region_data):
        iy = oy + i * (ih + gap)
        canvas.paste(insets[i], (ix, iy))
        cd.rectangle([ix, iy, ix + iw - 1, iy + ih - 1],
                     outline=_region_ink(style, rd["region"].id), width=3)

    # Footer legend and caption: generated from the style colours and the
    # user-supplied metadata, never from hardcoded protein names or bond hues.
    ly = title_h + margin + max(oh, inset_col_h) + 18
    f_leg = _font(style.font_legend)
    if style.show_legend:
        cx = margin
        bait_chain = config.regions[0].chain_b if config.regions else "B"
        partner_chain = config.regions[0].chain_a if config.regions else "A"
        for role, chain in (("bait", bait_chain), ("partner", partner_chain)):
            name = config.meta.display_name(role, chain)
            col = style.ink(role)
            cd.text((cx, ly), name, fill=col, font=f_leg)
            cx += int(cd.textlength(name, font=f_leg)) + 16
            cd.rectangle([cx, ly + 8, cx + 60, ly + 28], fill=col)
            cx += 92
        for label, col, _kind in legend_items(style):
            cd.text((cx, ly), label, fill=col, font=f_leg)
            cx += int(cd.textlength(label, font=f_leg)) + 14
            for x in range(cx, cx + 64, 14):
                cd.line([(x, ly + 18), (min(x + 8, cx + 64), ly + 18)],
                        fill=col, width=5)
            cx += 96
        ly += 46
    for line in wrapped_captions:
        cd.text((margin, ly), line, fill=style.ink("muted"), font=f_cap2)
        ly += 38

    title = expand_meta(style.title, config.meta)
    cd.text((margin, 18), title, fill=style.ink("text"),
            font=_font(style.font_title))

    prefix = style.prefix
    outputs: Dict[str, str] = {}
    if "png" in export:
        p = os.path.join(out_dir, f"{prefix}.png")
        canvas.save(p, dpi=(style.dpi, style.dpi))
        outputs["png"] = p
    if "tiff" in export:
        p = os.path.join(out_dir, f"{prefix}.tiff")
        canvas.save(p, compression="tiff_lzw", dpi=(style.dpi, style.dpi))
        outputs["tiff"] = p
    if "pdf" in export:
        p = os.path.join(out_dir, f"{prefix}.pdf")
        canvas.save(p, resolution=style.dpi)
        outputs["pdf"] = p
    if "svg" in export:
        p = os.path.join(out_dir, f"{prefix}.svg")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(
                '<svg xmlns="http://www.w3.org/2000/svg" '
                f'width="{cw}" height="{ch}" viewBox="0 0 {cw} {ch}">\n'
                f'<title>{escape(title)}</title>\n'
                '<desc>Composite of PyMOL ray-traced structures and PIL overlays. '
                'Geometry is supplied by the user; this framework embeds no project data.</desc>\n'
                f'<image href="{prefix}.png" width="100%" height="100%"/>\n'
                '</svg>\n'
            )
        outputs["svg"] = p
    return outputs


def _region_ink(style, region_id: str):
    from .config import _hx
    colour = style.region_colors.get(region_id)
    if colour:
        return tuple(int(v * 255) for v in _hx(colour))
    return style.ink("bait_ink")


def _rows_for_region(config, region):
    from .data import ContactTable
    if not hasattr(config, "_contact_cache"):
        table = ContactTable.read(config.contacts, config.columns, config.kind_aliases,
                                  analysis=getattr(config, "analysis", None))
        config._contact_cache = table.contacts
    return [c for c in config._contact_cache
            if region.lo <= c.bait_resi <= region.hi]


def _best_links(contacts):
    from .data import ContactTable
    return ContactTable(contacts).best_per_pair()


def render_all(config_path: str, out_dir: str, **kwargs) -> Dict[str, str]:
    from .config import FigureConfig
    return render_figure(FigureConfig.from_json(config_path), out_dir, **kwargs)
