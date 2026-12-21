"""Shared palette for HiPERCAM plotting."""

# Insertion order defines the legacy plotting colour indices.
COLOURS_BY_NAME = {
    "white": (1, 1, 1),
    "black": (0, 0, 0),
    "red": (0.898, 0, 0),
    "green": (0.082, 0.690, 0.102),
    "blue": (0.012, 0.263, 0.875),
    "pink": (1, 0.008, 0.553),
    "purple": (0.494, 0.118, 0.612),
    "turquoise": (0.024, 0.60, 0.675),
    "orange": (0.976, 0.451, 0.024),
    "mustard": (0.808, 0.702, 0.004),
    "magenta": (0.761, 0.0, 0.471),
    "mauve": (0.682, 0.443, 0.505),
    "vomit": (0.635, 0.643, 0.082),
    "darkred": (0.7, 0.008, 0.0),
    "mud": (0.498, 0.372, 0),
    "yellow": (0.95, 0.95, 0),
}

COLOUR_INDICES = {name: index for index, name in enumerate(COLOURS_BY_NAME)}
COLOURS_RGB = tuple(COLOURS_BY_NAME.values())
