import os
"""fig09: the owner's 2023 COMSOL results (Nalla & Gereige 2023), re-tiled on a clean grid.

The scientific images are NOT altered: they are only cropped of surrounding white margins and placed
on a common layout with consistent captions.  Source: the 2023 slide deck (private working repo).
"""
from io import BytesIO
from zipfile import ZipFile

from PIL import Image, ImageChops

from style import *

DECK = Path(os.environ.get("HEMOFLOW_PRIVATE_ROOT", "/nonexistent")) / "knowledge/papers/pdf/nalla-gereige-2023-slides.pptx"
PANELS = [("image22.png", "a  Sudden expansion: velocity field"), ("image24.png", "b  U-bend: shear stress (Pa)"),
          ("image18.png", "c  Maximum shear stress"), ("image25.png", "d  Exposure time"), ("image33.png", "e  Encapsulation index")]


def autocrop(img, pad=6):
    bg = Image.new("RGB", img.size, (255, 255, 255))
    box = ImageChops.difference(img, bg).getbbox()
    if not box:
        return img
    l, t, r, b = box
    return img.crop((max(0, l - pad), max(0, t - pad), min(img.width, r + pad), min(img.height, b + pad)))


def main():
    if not DECK.exists():
        print("fig09 skipped: 2023 deck not found"); return
    with ZipFile(DECK) as z:
        imgs = []
        for name, _ in PANELS:
            img = Image.open(BytesIO(z.read("ppt/media/" + name))).convert("RGB")
            if name == "image24.png":  # the colour bar is a separate image in the deck
                leg = Image.open(BytesIO(z.read("ppt/media/image41.png"))).convert("RGB")
                canvas = Image.new("RGB", (img.width + leg.width, max(img.height, leg.height)), "white")
                canvas.paste(img, (0, 0)); canvas.paste(leg, (img.width, 0)); img = canvas
            imgs.append(autocrop(img))
    fig = plt.figure(figsize=(11, 6.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.35, 1.35, 0.8], hspace=0.12, wspace=0.08, left=0.02, right=0.98, top=0.9, bottom=0.07)
    order = {"a": gs[0, 0], "c": gs[0, 1], "b": gs[0:2, 2], "d": gs[1, 0], "e": gs[1, 1]}
    for img, (_, label) in zip(imgs, PANELS):
        ax = fig.add_subplot(order[label[0]])
        ax.imshow(img, interpolation="lanczos")
        ax.axis("off")
        ax.set_title(label, loc="left", fontsize=10)
    fig.suptitle("2023 COMSOL results (inlet 0.05–1 mm, inlet velocity 0.1–1.5 m/s): Nalla & Gereige 2023", x=0.02, ha="left", fontsize=11)
    fig.text(0.02, 0.02, "Original 2023 images, cropped and re-tiled only (rainbow colour map is the original COMSOL output). Credit: Nalla & Gereige 2023.",
             fontsize=7.5, color=GREY)
    save(fig, "fig09_comsol_2023")


if __name__ == "__main__":
    main()
