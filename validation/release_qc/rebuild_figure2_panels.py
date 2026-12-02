"""Rebuild the 32 raster panels embedded in the source layout for Figure 2.

Install the dependencies in scripts/requirements.txt. Run with --dataset set
to the extracted imaging release and --out set to a separate output directory.
The CSV next to this script records zero-based slice indices and display boxes.
"""
import argparse
import csv
from pathlib import Path

import nibabel as nib
import numpy as np
import pydicom
from PIL import Image


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def render_window(array, low, high):
    return np.clip((array - low) * 255 / (high - low), 0, 255).astype(np.uint8)


def write_panel(array, path):
    with path.open("xb") as stream:
        Image.fromarray(array).save(stream, format="PNG")


def display_box(array, entry):
    x, y, width, height = map(int, entry.split(","))
    box = array[y:y + height, x:x + width]
    if box.shape != (height, width):
        raise ValueError(f"Display box {entry} exceeds the slice")
    return box


def rebuild(dataset, out):
    rows = read_csv(Path(__file__).with_name("figure_provenance.csv"))
    radiographs = {
        (row["sample_id"], int(row["nominal_angle_deg"])): row["relative_path"]
        for row in read_csv(dataset / "metadata/files.csv")
        if row["role"] == "radiograph"
    }
    out.mkdir(parents=True, exist_ok=True)
    for row_number, row in enumerate(rows):
        sample = row["sample_id"]
        for column, angle in enumerate((60, 75, 90, 105, 120)):
            dicom = pydicom.dcmread(dataset / radiographs[sample, angle])
            center, width = float(dicom.WindowCenter), float(dicom.WindowWidth)
            pixels = render_window(dicom.pixel_array.astype(float),
                                   center - width / 2, center + width / 2)
            write_panel(pixels, out / f"r{row_number}_c{column}_xray{angle}.png")

        volume = nib.load(dataset / row["ct_source_file"]).get_fdata()
        voxels = np.argwhere(volume > 1500)
        if not len(voxels):
            raise ValueError(f"No voxels above the section threshold in {sample}")
        indices = tuple(np.rint(np.median(voxels, axis=0)).astype(int))
        recorded = tuple(int(row[f"section_index_axis{a}"]) for a in (1, 2, 3))
        if indices != recorded:
            raise ValueError(f"Computed section indices differ for {sample}")
        i, j, _ = indices
        low, high = float(row["ct_window_low"]), float(row["ct_window_high"])
        mip = render_window(volume.max(axis=2).T, low, high)
        sec1 = render_window(volume[:, j, :].T[::-1], low, high)
        sec2 = render_window(volume[i, :, :].T[::-1], low, high)
        write_panel(mip, out / f"r{row_number}_c5_mip.png")
        write_panel(display_box(sec1, row["section_1_display_box_xywh"]),
                    out / f"r{row_number}_c6_sec1.png")
        write_panel(display_box(sec2, row["section_2_display_box_xywh"]),
                    out / f"r{row_number}_c7_sec2.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    dataset, out = args.dataset.resolve(), args.out.resolve()
    if out == dataset or dataset in out.parents:
        parser.error("Output must be outside the dataset")
    rebuild(dataset, out)
