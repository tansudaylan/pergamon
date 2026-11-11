"""Corner, marginal, pairwise, and four-feature views of an exoplanet subgroup."""

import argparse
from pathlib import Path

from pergamon import visualize_exoplanet_population


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=("nasa", "toi"), default="nasa")
    parser.add_argument("--features", nargs="+",
                        default=["radius", "mass", "equilibrium_temperature", "age"])
    parser.add_argument("--select", nargs=3, action="append", metavar=("FEATURE", "LOWER", "UPPER"), default=[])
    parser.add_argument("--log-feature", action="append", default=[])
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--cache-directory", type=Path)
    parser.add_argument("--output-directory", type=Path)
    parser.add_argument("--time-tag")
    parser.add_argument("--no-animation", action="store_true")
    parser.add_argument("--typeplotback", choices=("white", "dark"), default="white")
    parser.add_argument("--typefileplot", choices=("png", "pdf"), default="png")
    arguments = parser.parse_args(argv)
    selection = {feature: (float(lower), float(upper)) for feature, lower, upper in arguments.select}
    return visualize_exoplanet_population(
        arguments.features, source=arguments.source, selection=selection,
        scales={feature: "log" for feature in arguments.log_feature},
        download=arguments.download, cache_directory=arguments.cache_directory,
        output_directory=arguments.output_directory, time_tag=arguments.time_tag,
        animated=not arguments.no_animation, typeplotback=arguments.typeplotback,
        typefileplot=arguments.typefileplot)


if __name__ == "__main__":
    main()