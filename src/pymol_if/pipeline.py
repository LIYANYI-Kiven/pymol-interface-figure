"""End-to-end figure pipeline.

The pipeline is deliberately data-agnostic: chain IDs, residue ranges, colours,
labels and export names all come from :class:`FigureConfig`. No biological
project data is embedded in this module.
"""
from __future__ import annotations
from typing import Dict, List, Optional, Sequence, Tuple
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


def _labels(projected, draw, font, image_wh, colour_map):
    """Collision-aware label placement with leader lines."""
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
        draw.rounded_rectangle(box, radius=3, fill=colour_map.get("label_bg", (255, 255, 255)),
                               outline=colour_map.get("label_edge", (205, 205, 210)), width=1)
        draw.text((tx, ty), text, fill=ink, font=font)


def render_figure(config, out_dir: str, work_dir: Optional[str] = None,
                  export: Sequence[str] = ("png", "tiff", "pdf", "svg")) -> Dict[str, str]:
    """Render one figure from a FigureConfig. Returns a dict of output paths."""
    from PIL import Image, ImageDraw
    import PIL.Image as PILImage
    from .geometry import marker_detector, segment_box, dashed_line, dashed_rect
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
        core_b = {c.bait_resi for c in rd["links"] if c.kind in ("salt", "polar")}
        core_a = {c.partner_resi for c in rd["links"] if c.kind in ("salt", "polar")}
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
                        width={"salt": 7, "polar": 6, "hydrophobic": 4,
                               "clash": 5, "other": 3}.get(c.kind, 4))

        colour_map = {"leader": (180, 180, 185), "label_bg": tuple(style.ink("background")),
                      "label_edge": (205, 205, 210)}
        _labels(projected, draw, f_lab, (iw, ih), colour_map)

        cap = f"{region.id}  {region.label} ({region.lo}-{region.hi})"
        if rd["links"]:
            cap += f"  |  {len(rd['links'])} pairs"
        draw.rounded_rectangle([14, 12, 900, 72], radius=6,
                               fill=tuple(style.ink("background")),
                               outline=_region_ink(style, region.id),
                               width=3)
        draw.text((28, 20), cap, fill=style.ink("text"), font=f_cap)

        board = Image.new("RGB", (iw + style.list_width, ih), style.ink("background"))
        board.paste(img, (0, 0))
        bd = ImageDraw.Draw(board)
        half = (style.list_width - 24) // 2

        def short(chain, resi):
            return (atoms.resname(chain, resi)[:3].upper() or "X") + str(resi)

        if style.show_pair_table and rd["links"]:
            links = rd["links"]
            mid = (len(links) + 1) // 2
            for col, chunk in enumerate((links[:mid], links[mid:])):
                x0 = iw + 6 + col * half
                bd.rounded_rectangle([x0, 14, x0 + half - 12, 62], radius=6,
                                     fill=style.ink("muted"))
                bd.text((x0 + 10, 22), f"Pairs ({len(links)}) [{col + 1}/2]",
                        fill=style.ink("background"), font=f_head)
                for i, c in enumerate(chunk):
                    cy = 74 + i * 33
                    if cy > ih - 96:
                        break
                    bd.rounded_rectangle([x0 + 4, cy + 2, x0 + 14, cy + 22],
                                         radius=2, fill=style.bond_colour(c.kind))
                    bd.text((x0 + 22, cy),
                            f"{short(region.chain_b, c.bait_resi)}-{short(region.chain_a, c.partner_resi)}  {c.distance:.2f}",
                            fill=style.ink("text"), font=f_pair)
            bd.text((iw + 18, ih - 66),
                    "Salt bridge  |  Polar contact  |  Hydrophobic  |  Other",
                    fill=style.ink("muted"), font=f_note)
        insets.append(board)

    cmd.quit()

    # Assembly ----------------------------------------------------------------
    ov = PILImage.open(ov_path).convert("RGB")
    od = ImageDraw.Draw(ov)
    for rd in region_data:
        dashed_rect(od, rd["box"], _region_ink(style, rd["region"].id))

    margin, title_h, gap, gap_col = 60, 100, 42, 70
    n = len(insets)
    inset_col_h = n * ih + (n - 1) * gap
    cw = margin + ow + gap_col + iw + style.list_width + margin
    ch = title_h + margin + max(oh, inset_col_h) + margin + 104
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

    f_title = _font(style.font_title)
    cd.text((margin, 18), style.title, fill=style.ink("text"), font=f_title)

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
                f'<title>{style.title}</title>\n'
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
        table = ContactTable.read(config.contacts, config.columns, config.kind_aliases)
        config._contact_cache = table.contacts
    return [c for c in config._contact_cache
            if region.lo <= c.bait_resi <= region.hi]


def _best_links(contacts):
    from .data import ContactTable
    return ContactTable(contacts).best_per_pair()


def render_all(config_path: str, out_dir: str, **kwargs) -> Dict[str, str]:
    from .config import FigureConfig
    return render_figure(FigureConfig.from_json(config_path), out_dir, **kwargs)
