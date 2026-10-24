"""Pictograms of the CYP2C9 genotypes of the populations by ethnicity.

Every population is 100 persons colored by the frequency of their genotype, the
pictograms are combined into one image:

    python generate_pictogram.py [output_dir]
"""

import argparse
from pathlib import Path

from PIL import Image

from pkdb_models.models.glimepiride import MODEL

#: the icon of a person
ICON_PATH = Path(__file__).resolve().parent / "person.png"

#: frequency of the genotypes [%] by population (*1/*1, *1/*2, *1/*3, *3/*3, Other)
POPULATION_FREQUENCIES: dict[str, list[float]] = {
    "Afr. Amer./Afro-Carib.": [75.87, 3.91, 2.35, 0.02, 17.85],
    "American": [83.15, 6.09, 5.48, 0.09, 5.19],
    "Central/South Asian": [59.62, 17.57, 16.96, 1.21, 4.64],
    "East Asian": [83.79, 0.39, 6.89, 0.14, 8.80],
    "European": [62.85, 20.18, 11.98, 0.57, 4.42],
    "Latino": [74.34, 13.15, 6.92, 0.16, 5.42],
    "Near Eastern": [61.13, 20.29, 12.90, 0.68, 5.00],
    "Oceanian": [91.22, 5.60, 2.98, 0.02, 0.18],
    "Sub-Saharan African": [52.64, 1.90, 1.62, 0.01, 43.83],
}

#: color of each genotype
CYP2C9_COLORS: dict[str, str] = {
    "*1/*1": "black",
    "*1/*2": "#b589d6",
    "*1/*3": "#804fb3",
    "*3/*3": "#552586",
    "Other": "grey",
}

# grid of the icons
GRID_ROWS, GRID_COLS = 5, 20
ICON_SIZE = 500


def create_pictogram(icon: Image.Image, frequencies: list[float], path: Path) -> None:
    """Create the pictogram of a population.

    Args:
        icon: the icon of a person.
        frequencies: the frequencies of the genotypes of `CYP2C9_COLORS` [%].
        path: path of the pictogram.
    """
    # Compute rounded count of each genotype
    counts = {
        genotype: round(frequencies[k]) for k, genotype in enumerate(CYP2C9_COLORS)
    }

    # Flatten into a list with multiple entries per genotype
    icon_genotypes: list[str] = []
    for genotype, count in counts.items():
        icon_genotypes += [genotype] * count

    # Setup canvas size
    row_spacing, col_spacing = 5, 3
    canvas_width = GRID_COLS * (ICON_SIZE + col_spacing)
    canvas_height = GRID_ROWS * (ICON_SIZE + row_spacing)
    canvas = Image.new("RGBA", (canvas_width, canvas_height), (255, 255, 255, 0))

    # Paste colored icons to canvas
    for index, genotype in enumerate(icon_genotypes):
        row = index // GRID_COLS
        col = index % GRID_COLS

        # Tint the icon according to genotype color
        tint = Image.new("RGBA", icon.size, CYP2C9_COLORS[genotype])
        colored_icon = Image.composite(tint, icon, icon)

        canvas.paste(
            colored_icon, (col * ICON_SIZE, row * ICON_SIZE), mask=colored_icon
        )

    # Resize and save the pictogram
    final_size = (400, 300)
    canvas = canvas.resize(final_size, resample=Image.Resampling.LANCZOS)
    canvas.save(path)


def run(output_dir: Path) -> Path:
    """Create the pictograms of the populations and their combination.

    Args:
        output_dir: directory of the pictograms.

    Returns:
        The path of the combined image.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load and resize the person icon
    icon = Image.open(ICON_PATH).convert("RGBA").resize((ICON_SIZE, ICON_SIZE))

    # Generate pictograms per population
    for population, frequencies in POPULATION_FREQUENCIES.items():
        safe_name = population.replace("/", "_").replace(" ", "_").replace(".", "")
        create_pictogram(icon, frequencies, output_dir / f"{safe_name}.png")

    # Combine all individual pictograms into one composite image
    pictogram_files = sorted(
        f
        for f in output_dir.glob("*.png")
        if not f.stem.startswith("cyp2c9_ethnicities_combined")
    )
    images = [Image.open(f).convert("RGBA") for f in pictogram_files]

    # Use first image size as base for layout
    img_width, img_height = images[0].size
    spacing = 20

    # Calculate final width of combined image
    total_width = len(images) * img_width + (len(images) - 1) * spacing
    composite = Image.new("RGBA", (total_width, img_height), (255, 255, 255, 255))

    # Paste all individual images side by side
    for index, img in enumerate(images):
        x = index * (img_width + spacing)
        composite.paste(img, (x, 0), mask=img)

    # Save the final combined image
    path = output_dir / "cyp2c9_ethnicities_combined.png"
    composite.save(path)
    return path


def main() -> None:
    """Create the pictograms in the given directory."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "output_dir",
        nargs="?",
        type=Path,
        default=MODEL.results_dir / "cyp2c9_pictograms",
        help="directory of the pictograms (default: `cyp2c9_pictograms` of the results)",
    )
    run(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()
