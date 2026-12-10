"""Coordinate projection helpers.

Two strategies are provided:
  1. analytic orthographic projection from ``cmd.get_view()`` (fast, exact);
  2. colour-marker detection from a PyMOL screenshot (robust to view changes).
"""
from __future__ import annotations
from typing import Callable, Optional, Tuple
import os

import numpy as np

View = Tuple[float, ...]


def projector(view: View, image_wh: Tuple[int, int]) -> Callable[[Tuple[float, float, float]], Tuple[float, float]]:
    """Return a function mapping world coordinates to image pixel coordinates."""
    rotation = np.array(view[0:9], dtype=float).reshape(3, 3)
    camera = np.array(view[12:15], dtype=float)
    width = float(view[16])
    height = float(view[17])
    px_w, px_h = image_wh

    def project(xyz) -> Tuple[float, float]:
        u = rotation @ (np.array(xyz, dtype=float) - camera)
        sx = (u[0] / width + 0.5) * px_w
        sy = (0.5 - u[1] / height) * px_h
        return float(sx), float(sy)
    return project


def marker_detector(cmd, png_path: str, image_wh: Tuple[int, int],
                    colour: str = "red", marker_name: str = "if_marker",
                    scale: float = 0.5, dpi: int = 300,
                    hide_selection: str = "if_any") -> Callable[[Tuple[float, float, float]], Optional[Tuple[float, float]]]:
    """Return a function that locates a world point on a rendered image.

    A bright pseudoatom is drawn, a screenshot is taken, and the coloured
    pixels are centroided. This works even when the view is manipulated
    between renders. ``hide_selection`` is hidden while the marker is drawn.
    """
    import PIL.Image as Image
    width, height = image_wh

    def detect(xyz) -> Optional[Tuple[float, float]]:
        for name in [n for n in cmd.get_names() if n.startswith(marker_name)]:
            cmd.delete(name)
        cmd.pseudoatom(marker_name, pos=list(xyz), color=colour)
        cmd.show("spheres", marker_name)
        cmd.set("sphere_scale", scale, marker_name)
        cmd.hide("everything", hide_selection)
        cmd.bg_color("white")
        cmd.png(png_path, width=width, height=height, dpi=dpi, ray=0)
        img = np.array(Image.open(png_path).convert("RGB"))
        if colour == "red":
            mask = (img[:, :, 0] > 180) & (img[:, :, 1] < 100) & (img[:, :, 2] < 100)
        else:
            mask = (img[:, :, 1] > 180) & (img[:, :, 0] < 100) & (img[:, :, 2] < 100)
        ys, xs = np.where(mask)
        for name in [n for n in cmd.get_names() if n.startswith(marker_name)]:
            cmd.delete(name)
        if len(xs) < 10:
            return None
        return float(xs.mean()), float(ys.mean())
    return detect


def segment_box(points, padding: int, bounds: Tuple[int, int]) -> Tuple[int, int, int, int]:
    pts = [p for p in points if p is not None]
    if not pts:
        w, h = bounds
        return (int(w * .30), int(h * .30), int(w * .70), int(h * .70))
    return (max(10, min(p[0] for p in pts) - padding),
            max(10, min(p[1] for p in pts) - padding),
            min(bounds[0] - 10, max(p[0] for p in pts) + padding),
            min(bounds[1] - 10, max(p[1] for p in pts) + padding))


def auto_crop_box(image, margin: float = 0.04,
                  background=(255, 255, 255)) -> Tuple[int, int, int, int]:
    """Find the non-background extent of a rendered image.

    Used when a saved PSE locks the camera and ``cmd.zoom()`` has no effect in
    headless mode: crop to what is actually drawn, then rescale.
    """
    arr = np.asarray(image.convert("RGB"), dtype=np.int16)
    bg = np.asarray(background, dtype=np.int16)
    mask = np.abs(arr - bg).max(axis=2) > 12
    ys, xs = np.where(mask)
    h, w = mask.shape
    if len(xs) < 10:
        return (0, 0, w, h)
    x0, x1 = int(xs.min()), int(xs.max()) + 1
    y0, y1 = int(ys.min()), int(ys.max()) + 1
    px = max(2, int((x1 - x0) * margin)) if margin > 0 else 0
    py = max(2, int((y1 - y0) * margin)) if margin > 0 else 0
    return (max(0, x0 - px), max(0, y0 - py),
            min(w, x1 + px), min(h, y1 + py))


def remap_box(box, crop_box, target_wh) -> Tuple[int, int, int, int]:
    """Map a box from source-image coordinates into a cropped/rescaled image."""
    cx0, cy0, cx1, cy1 = crop_box
    sx = float(target_wh[0]) / max(1, cx1 - cx0)
    sy = float(target_wh[1]) / max(1, cy1 - cy0)
    return (int(round((box[0] - cx0) * sx)), int(round((box[1] - cy0) * sy)),
            int(round((box[2] - cx0) * sx)), int(round((box[3] - cy0) * sy)))


def dashed_line(draw, a: Tuple[float, float], b: Tuple[float, float],
                colour, width: int = 6, dash: float = 20.0, gap: float = 12.0):
    x0, y0 = a
    x1, y1 = b
    length = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
    if length < 1:
        return
    pos = 0.0
    while pos < length:
        end = min(pos + dash, length)
        draw.line([(x0 + (x1 - x0) * pos / length, y0 + (y1 - y0) * pos / length),
                   (x0 + (x1 - x0) * end / length, y0 + (y1 - y0) * end / length)],
                  fill=colour, width=width)
        pos += dash + gap


def dashed_rect(draw, box, colour, width: int = 4, dash: float = 22.0,
                gap: float = 14.0):
    x0, y0, x1, y1 = box
    for x in range(int(x0), int(x1), int(dash + gap)):
        draw.line([(x, y0), (min(x + dash, x1), y0)], fill=colour, width=width)
        draw.line([(x, y1), (min(x + dash, x1), y1)], fill=colour, width=width)
    for y in range(int(y0), int(y1), int(dash + gap)):
        draw.line([(x0, y), (x0, min(y + dash, y1))], fill=colour, width=width)
        draw.line([(x1, y), (x1, min(y + dash, y1))], fill=colour, width=width)
