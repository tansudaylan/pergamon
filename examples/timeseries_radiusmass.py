"""Generate reusable mass-radius figure variants with Pergamon."""

import argparse
from pathlib import Path

from pergamon import load_mass_radius_models, read_discovery_inputs, write_mass_radius_series


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-directory", type=Path)
    parser.add_argument("--output-directory", type=Path)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--highlight-host", action="append", default=[])
    parser.add_argument("--variant", choices=("static", "timeseries_radiusmass", "temperature"),
                        default="timeseries_radiusmass")
    parser.add_argument("--typeplotback", choices=("white", "dark"), default="white")
    parser.add_argument("--typefileplot", choices=("png", "pdf"), default="png")
    arguments = parser.parse_args(argv)
    models, model_sources = load_mass_radius_models(arguments.cache_directory, download=arguments.download)
    planets, highlights, archive = read_discovery_inputs(
        arguments.cache_directory, arguments.download, highlight_hosts=arguments.highlight_host)
    options = ({"emphasis_models": ["1% H2, 300 K", "1% H2, 700 K", "1% H2, 1000 K"]}
               if arguments.variant == "temperature" else {})
    return write_mass_radius_series(
        models, planets, highlights, arguments.output_directory,
        variant=arguments.variant, typeplotback=arguments.typeplotback,
        typefileplot=arguments.typefileplot,
        highlight_label=", ".join(arguments.highlight_host) or "Highlighted hosts",
        model_reference="Zeng et al. 2019",
        source_provenance={"archive": archive, "model_sources": model_sources}, **options)


if __name__ == "__main__":
    main()