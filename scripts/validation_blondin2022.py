#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# ///
"""Make the toy06 model of a code comparison for ARTIS, and compare the results with the published results.

Blondin et al. (2022), A&A, 668, A163, doi:10.1051/0004-6361/202244134, arXiv:2209.11671 compares the radiative
transfer codes on four models of Type Ia supernovae. The data repository github.com/sn-rad-trans/data1 holds the
input models and the results. The script downloads its files at run time from one fixed commit, and it checks the
SHA-256 checksum of each file.

The subcommands:
- makemodel: write model.txt and abundances.txt of toy06 into a model folder.
- published: compare the results of a model folder with the published ARTIS results.
- folders: compare the results of two model folders, e.g. for the Monte Carlo noise between two builds.

The script prints the measured differences. It applies no tolerance.
"""

import argparse
import hashlib
import math
import re
import shutil
import subprocess
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

if sys.version_info < (3, 11):  # ruff: ignore[outdated-version-block]
    sys.exit(f"validation_blondin2022.py needs python3 3.11 or later. This python3 is {sys.version.split()[0]}.")

DATA1_URL = "https://raw.githubusercontent.com/sn-rad-trans/data1/df65d681cc821305d18b62afb7973c96790ecd52"

# the path in the data repository and the SHA-256 checksum of each file
DATA1_FILES = {
    "snia_toy06_2d.dat": (
        "input_models/snia_toy06_2d.dat",
        "541a5890e943cfb13e7c31be13424e80a9db19bb244bbe0a0fb1a4000ceba175",
    ),
    "lbol_edep_toy06_artis.txt": (
        "toy06/lbol_edep_toy06_artis.txt",
        "e2c2931b1e9636eb0bf50fbfc5020e8e913b1540c6e4fa6a6a01e5c27df89aa6",
    ),
    "spectra_toy06_artis.txt": (
        "toy06/spectra_toy06_artis.txt",
        "bab261c61bbad776d684fb19c9fc5e13c6ee21f7e553d23338978d32ddd35b50",
    ),
}

REPOSITORY_PATH = Path(__file__).resolve().parent.parent
DEFAULT_DOWNLOAD_FOLDER = REPOSITORY_PATH / "validation" / "downloads"

# the published times have two decimals, and the shortest timestep of the toy06 setup is longer than 0.08 days
TIME_MATCH_TOLERANCE_DAYS = 0.01

# the relative difference of two wavelengths that the script takes as the same wavelength. The published wavelengths
# have two decimals
WAVELENGTH_MATCH_RELATIVE_TOLERANCE = 1e-4


@dataclass(frozen=True)
class LightCurve:
    """The bolometric luminosity [erg/s] at the midpoint [days] of each timestep."""

    times_days: list[float]
    luminosities_erg_per_s: list[float]


@dataclass(frozen=True)
class Spectra:
    """The luminosity per wavelength L_lambda [erg/s/Angstrom] at each time [days] and each wavelength [Angstrom]."""

    times_days: list[float]
    wavelengths_angstrom: list[float]
    luminosity_lambda_of_time: list[list[float]]


def get_artis_constant(name: str) -> float:
    """Return the value of a constant of constants.h, so that the conversions use the values of sn3d."""
    constants_h = (REPOSITORY_PATH / "constants.h").read_text(encoding="utf-8")
    match = re.search(rf"constexpr double {name} = ([0-9.eE+-]+);", constants_h)
    if match is None:
        sys.exit(f"constants.h has no constant {name}")
    return float(match.group(1))


def download_data1_file(filename: str, download_folder: Path) -> Path:
    """Return the path of a file of the data repository. Download the file if the download folder does not hold it."""
    repopath, sha256 = DATA1_FILES[filename]
    filepath = download_folder / filename
    if not filepath.is_file():
        download_folder.mkdir(parents=True, exist_ok=True)
        url = f"{DATA1_URL}/{repopath}"
        print(f"Download {url}")
        part_path = filepath.with_name(f"{filename}.part")
        with urllib.request.urlopen(url, timeout=60) as response, part_path.open("wb") as part_file:
            shutil.copyfileobj(response, part_file)
        part_path.rename(filepath)

    actual_sha256 = hashlib.sha256(filepath.read_bytes()).hexdigest()
    if actual_sha256 != sha256:
        sys.exit(f"{filepath} has the SHA-256 checksum {actual_sha256}, not {sha256}. Remove the file and run again.")
    return filepath


def read_text_maybe_zst(filepath_plain: Path) -> str:
    """Return the text of an output file. A build with libzstd writes the file with the extension .zst."""
    zst_path = filepath_plain.with_name(f"{filepath_plain.name}.zst")
    if filepath_plain.is_file():
        return filepath_plain.read_text(encoding="utf-8")
    if not zst_path.is_file():
        sys.exit(f"{filepath_plain} and {zst_path} do not exist")
    try:
        from compression import zstd
    except ImportError:
        # python3 older than 3.14 has no zstd module
        if shutil.which("zstd") is None:
            sys.exit(f"Python {sys.version.split()[0]} cannot read {zst_path}. Install zstd or use python3 3.14.")
        return subprocess.run(["zstd", "-dc", str(zst_path)], check=True, capture_output=True, text=True).stdout
    return zstd.decompress(zst_path.read_bytes()).decode("utf-8")


def read_number_rows(text: str) -> list[list[float]]:
    """Return the rows of numbers of a text, without the empty lines and the comment lines."""
    return [[float(value) for value in line.split()] for line in text.splitlines() if line.strip() and line[0] != "#"]


def read_published_lightcurve(filepath: Path) -> LightCurve:
    """Read a file lbol_edep_<model>_<code>.txt. The columns are the time [days], Lbol [erg/s], and Edep [erg/s]."""
    rows = read_number_rows(filepath.read_text(encoding="utf-8"))
    return LightCurve(times_days=[row[0] for row in rows], luminosities_erg_per_s=[row[1] for row in rows])


def read_published_spectra(filepath: Path) -> Spectra:
    """Read a file spectra_<model>_<code>.txt. Each row holds a wavelength [Angstrom] and L_lambda of each time."""
    text = filepath.read_text(encoding="utf-8")
    times_days = next(
        [float(value) for value in line.removeprefix("#TIMES[d]:").split()]
        for line in text.splitlines()
        if line.startswith("#TIMES[d]:")
    )
    rows = read_number_rows(text)
    return Spectra(
        times_days=times_days,
        wavelengths_angstrom=[row[0] for row in rows],
        luminosity_lambda_of_time=[[row[1 + time_index] for row in rows] for time_index in range(len(times_days))],
    )


def get_escape_surface_speed_cm_per_s(modelfolder: Path) -> float:
    """Return the speed [cm/s] of the corners of the 3D Cartesian grid, where the packets of the toy06 setup escape."""
    options_text = (modelfolder / "artisoptions.h").read_text(encoding="utf-8")
    selects_cartesian_grid = "GRID_TYPE_OVERRIDE = GridType::CARTESIAN3D;" in options_text
    if not selects_cartesian_grid or "FORCE_SPHERICAL_ESCAPE_SURFACE = true;" in options_text:
        sys.exit(
            f"The artisoptions.h of {modelfolder} does not select the 3D Cartesian grid with the escape at its "
            "corners. The script supports only the grid of setup.sh."
        )
    # model.txt of format version 1 for a 1D model: the number of cells, t_model, and a row for each cell
    model_rows = read_number_rows((modelfolder / "model.txt").read_text(encoding="utf-8"))
    vmax_cm_per_s = model_rows[-1][1] * 1e5
    return math.sqrt(3.0) * vmax_cm_per_s


def get_timesteps_with_light_of_whole_model(modelfolder: Path) -> list[int]:
    """Return the timesteps that have the light from the whole model, with the rule of artistools.

    The light of the far side of the ejecta reaches the observer later than the light of the near side. An observer
    time t has the light from the whole model if t > tmin (1 + v_esc / c) and t < t_end (1 - v_esc / c). v_esc is the
    speed of the escape surface, and t_end is the end of the last timestep that the run completed.
    """
    timestep_rows = read_number_rows(read_text_maybe_zst(modelfolder / "timesteps.out"))
    tstarts_days = [row[1] for row in timestep_rows]
    tends_days = [row[1] + row[3] for row in timestep_rows]
    # deposition.out has a row for each timestep that the run completed
    last_timestep = max(int(row[0]) for row in read_number_rows(read_text_maybe_zst(modelfolder / "deposition.out")))
    escape_speed_over_c = get_escape_surface_speed_cm_per_s(modelfolder) / get_artis_constant("CLIGHT")
    time_start_days = tstarts_days[0] * (1.0 + escape_speed_over_c)
    time_end_days = tends_days[last_timestep] * (1.0 - escape_speed_over_c)
    timesteps_with_light_of_whole_model = [
        timestep
        for timestep in range(last_timestep + 1)
        if tstarts_days[timestep] >= time_start_days and tends_days[timestep] <= time_end_days
    ]
    print(
        f"  {modelfolder}: the run completed the timesteps 0 to {last_timestep}. The escape surface has the speed "
        f"{escape_speed_over_c:.3f} c, so the light from the whole model arrives from {time_start_days:.2f} to "
        f"{time_end_days:.2f} d."
    )
    if timesteps_with_light_of_whole_model:
        print(
            f"  The comparison uses the timesteps {timesteps_with_light_of_whole_model[0]} to "
            f"{timesteps_with_light_of_whole_model[-1]}."
        )
    else:
        sys.exit(f"{modelfolder} has no timestep with the light from the whole model. Run more timesteps.")
    return timesteps_with_light_of_whole_model


def read_artis_lightcurve(modelfolder: Path, timesteps: list[int]) -> LightCurve:
    """Read light_curve.out of a model folder. Column 2 is the luminosity in the rest frame [L_sun]."""
    rows = read_number_rows(read_text_maybe_zst(modelfolder / "light_curve.out"))
    lsun_erg_per_s = get_artis_constant("LSUN")
    # the rows are in the sequence of the timesteps
    return LightCurve(
        times_days=[rows[timestep][0] for timestep in timesteps],
        luminosities_erg_per_s=[rows[timestep][1] * lsun_erg_per_s for timestep in timesteps],
    )


def read_artis_spectra(modelfolder: Path, timesteps: list[int]) -> Spectra:
    """Read spec.out of a model folder and convert F_nu at 1 Mpc [erg/s/cm^2/Hz] to L_lambda [erg/s/Angstrom]."""
    header, *rows = read_number_rows(read_text_maybe_zst(modelfolder / "spec.out"))
    clight_cm_per_s = get_artis_constant("CLIGHT")
    parsec_cm = get_artis_constant("PARSEC")
    sphere_area_1mpc_cm2 = 4.0 * math.pi * (1e6 * parsec_cm) ** 2
    clight_angstrom_per_s = clight_cm_per_s * 1e8

    # the wavelength increases when the frequency decreases
    rows.sort(key=lambda row: -row[0])
    frequencies_hz = [row[0] for row in rows]
    # the header row holds a 0, and then the midpoint of each timestep in sequence
    return Spectra(
        times_days=[header[1 + timestep] for timestep in timesteps],
        wavelengths_angstrom=[clight_angstrom_per_s / nu for nu in frequencies_hz],
        luminosity_lambda_of_time=[
            [
                row[1 + timestep] * sphere_area_1mpc_cm2 * nu**2 / clight_angstrom_per_s
                for nu, row in zip(frequencies_hz, rows, strict=True)
            ]
            for timestep in timesteps
        ],
    )


def interpolate_linear(x_values: list[float], y_values: list[float], x: float) -> float:
    """Return y at x by linear interpolation. The x values increase, and x is inside their range."""
    upperindex = next(index for index, x_value in enumerate(x_values) if x_value >= x)
    if upperindex == 0:
        return y_values[0]
    x_low, x_high = x_values[upperindex - 1], x_values[upperindex]
    y_low, y_high = y_values[upperindex - 1], y_values[upperindex]
    return y_low + (y_high - y_low) * (x - x_low) / (x_high - x_low)


def get_nearest_index(values: list[float], target: float) -> int:
    """Return the index of the value that is nearest to the target."""
    return min(range(len(values)), key=lambda index: abs(values[index] - target))


def compare_lightcurves(reference: LightCurve, model: LightCurve, print_each_time: bool) -> None:
    """Print the relative difference of the model luminosity from the reference luminosity at the reference times."""
    print("\nBolometric light curve")
    model_t_first, model_t_last = model.times_days[0], model.times_days[-1]
    times_days: list[float] = []
    reference_luminosities: list[float] = []
    model_luminosities: list[float] = []
    count_interpolated = 0
    for time_days, reference_luminosity in zip(reference.times_days, reference.luminosities_erg_per_s, strict=True):
        if not model_t_first - TIME_MATCH_TOLERANCE_DAYS <= time_days <= model_t_last + TIME_MATCH_TOLERANCE_DAYS:
            continue
        nearest_index = get_nearest_index(model.times_days, time_days)
        if abs(model.times_days[nearest_index] - time_days) <= TIME_MATCH_TOLERANCE_DAYS:
            model_luminosity = model.luminosities_erg_per_s[nearest_index]
        else:
            model_luminosity = interpolate_linear(model.times_days, model.luminosities_erg_per_s, time_days)
            count_interpolated += 1
        times_days.append(time_days)
        reference_luminosities.append(reference_luminosity)
        model_luminosities.append(model_luminosity)

    if not times_days:
        print(
            f"  The model times ({model_t_first:.2f} to {model_t_last:.2f} d) and the reference times "
            f"({reference.times_days[0]:.2f} to {reference.times_days[-1]:.2f} d) do not overlap."
        )
        return

    print(
        f"  {len(times_days)} reference times from {times_days[0]:.2f} to {times_days[-1]:.2f} d. "
        f"{len(times_days) - count_interpolated} have a model timestep with the same midpoint, and "
        f"{count_interpolated} use a linear interpolation between two model timesteps."
    )
    relative_differences = [
        model_luminosity / reference_luminosity - 1.0
        for model_luminosity, reference_luminosity in zip(model_luminosities, reference_luminosities, strict=True)
    ]
    if print_each_time:
        print("  time[d]  L_reference[erg/s]  L_model[erg/s]  L_model/L_reference-1")
        for time_days, reference_luminosity, model_luminosity, relative_difference in zip(
            times_days, reference_luminosities, model_luminosities, relative_differences, strict=True
        ):
            print(
                f"  {time_days:7.2f}  {reference_luminosity:18.4e}  {model_luminosity:14.4e}  "
                f"{relative_difference:+.4f}"
            )

    absolute_relative_differences = [abs(relative_difference) for relative_difference in relative_differences]
    index_max_absolute_relative_difference = max(
        range(len(relative_differences)), key=lambda index: absolute_relative_differences[index]
    )
    print(f"  mean of L_model/L_reference - 1: {sum(relative_differences) / len(relative_differences):+.4f}")
    print(f"  mean of |L_model/L_reference - 1|: {sum(absolute_relative_differences) / len(relative_differences):.4f}")
    print(
        f"  maximum of |L_model/L_reference - 1|: "
        f"{absolute_relative_differences[index_max_absolute_relative_difference]:.4f} "
        f"at {times_days[index_max_absolute_relative_difference]:.2f} d"
    )

    # the maximum of the values at the common times, not a fit
    index_peak_reference = max(range(len(reference_luminosities)), key=lambda index: reference_luminosities[index])
    index_peak_model = max(range(len(model_luminosities)), key=lambda index: model_luminosities[index])
    print(
        "  maximum luminosity at the common times: "
        f"reference {reference_luminosities[index_peak_reference]:.4e} erg/s at "
        f"{times_days[index_peak_reference]:.2f} d, model {model_luminosities[index_peak_model]:.4e} erg/s at "
        f"{times_days[index_peak_model]:.2f} d"
    )
    print(
        f"  maximum luminosity at the common times, L_model/L_reference - 1: "
        f"{model_luminosities[index_peak_model] / reference_luminosities[index_peak_reference] - 1.0:+.4f}"
    )


def integrate_trapezoid(x_values: list[float], y_values: list[float]) -> float:
    """Return the integral of y over x with the trapezoidal rule."""
    return sum(
        0.5 * (y_values[index] + y_values[index + 1]) * (x_values[index + 1] - x_values[index])
        for index in range(len(x_values) - 1)
    )


def compare_spectra(
    reference: Spectra,
    model: Spectra,
    reference_lightcurve: LightCurve,
    epochs: list[str],
    wavelength_min_angstrom: float,
    wavelength_max_angstrom: float,
) -> None:
    """Print the difference of the model spectrum from the reference spectrum at each epoch."""
    print(f"\nSpectra from {wavelength_min_angstrom:.0f} to {wavelength_max_angstrom:.0f} Angstrom")
    wavelength_indices = [
        index
        for index, wavelength in enumerate(reference.wavelengths_angstrom)
        if wavelength_min_angstrom <= wavelength <= wavelength_max_angstrom
    ]
    wavelengths = [reference.wavelengths_angstrom[index] for index in wavelength_indices]
    same_wavelengths = len(model.wavelengths_angstrom) == len(reference.wavelengths_angstrom) and all(
        abs(model_wavelength / reference_wavelength - 1.0) <= WAVELENGTH_MATCH_RELATIVE_TOLERANCE
        for model_wavelength, reference_wavelength in zip(
            model.wavelengths_angstrom, reference.wavelengths_angstrom, strict=True
        )
    )
    if same_wavelengths:
        print("  The model and the reference have the same wavelength bins.")
    else:
        print("  The wavelength bins differ. The script interpolates the model spectrum to the reference wavelengths.")

    for epoch in epochs:
        if epoch == "peak":
            index_peak = max(
                range(len(reference_lightcurve.times_days)),
                key=lambda index: reference_lightcurve.luminosities_erg_per_s[index],
            )
            target_time_days = reference_lightcurve.times_days[index_peak]
        else:
            target_time_days = float(epoch)

        reference_time_index = get_nearest_index(reference.times_days, target_time_days)
        reference_time_days = reference.times_days[reference_time_index]
        model_time_index = get_nearest_index(model.times_days, reference_time_days)
        model_time_days = model.times_days[model_time_index]
        print(
            f"  epoch {epoch}: reference spectrum at {reference_time_days:.2f} d, "
            f"model spectrum at {model_time_days:.2f} d"
        )
        if abs(model_time_days - reference_time_days) > TIME_MATCH_TOLERANCE_DAYS:
            print(
                "    The timesteps that the script uses do not include this time. The script compares no spectrum here."
            )
            continue

        reference_luminosity_lambda = [
            reference.luminosity_lambda_of_time[reference_time_index][index] for index in wavelength_indices
        ]
        if same_wavelengths:
            model_luminosity_lambda = [
                model.luminosity_lambda_of_time[model_time_index][index] for index in wavelength_indices
            ]
        else:
            model_luminosity_lambda = [
                interpolate_linear(
                    model.wavelengths_angstrom, model.luminosity_lambda_of_time[model_time_index], wavelength
                )
                for wavelength in wavelengths
            ]

        reference_integral = integrate_trapezoid(wavelengths, reference_luminosity_lambda)
        model_integral = integrate_trapezoid(wavelengths, model_luminosity_lambda)
        absolute_difference_integral = integrate_trapezoid(
            wavelengths,
            [
                abs(model_value - reference_value)
                for model_value, reference_value in zip(
                    model_luminosity_lambda, reference_luminosity_lambda, strict=True
                )
            ],
        )
        print(
            f"    int(L_model dlambda) / int(L_reference dlambda) - 1: {model_integral / reference_integral - 1.0:+.4f}"
        )
        print(
            "    int(|L_model - L_reference| dlambda) / int(L_reference dlambda): "
            f"{absolute_difference_integral / reference_integral:.4f}"
        )


def write_toy06_model(modelfolder: Path, download_folder: Path) -> None:
    """Write model.txt and abundances.txt of toy06 from the file snia_toy06_2d.dat of the data repository.

    Section 4.1.1 of Blondin et al. (2022) gives the columns of the file. The mass fractions of columns 13 to 21 are at
    the snapshot time of 2 days. Column 8 gives the Ti mass fraction, and Ti has no column in 13 to 21. The model files
    of ARTIS use these mass fractions and the same snapshot time.

    The temperature T of column 12 comes from the radiation energy of each shell at 2 days (Eq. 8 of the paper). The
    column q of model.txt gives this energy per mass, q = a T^4 / rho with the radiation constant a = 4 sigma / c.
    """
    toy_model_path = download_data1_file("snia_toy06_2d.dat", download_folder)
    text = toy_model_path.read_text(encoding="utf-8")
    match_tend = re.search(r"tend = ([0-9.eE+-]+) DAYS", text)
    if match_tend is None:
        sys.exit(f"{toy_model_path} has no snapshot time 'tend = ... DAYS'")
    t_model_days = float(match_tend.group(1))
    rows = read_number_rows(text)
    if any(len(row) != 21 for row in rows):
        sys.exit(f"{toy_model_path} has a row that does not have 21 columns")

    vel_mid_kmps = [row[1] for row in rows]
    shell_width_kmps = vel_mid_kmps[1] - vel_mid_kmps[0]
    if any(
        abs(vel_mid_kmps[index] - (index + 0.5) * shell_width_kmps) > 1e-6 * shell_width_kmps
        for index in range(len(rows))
    ):
        sys.exit(f"{toy_model_path} does not have shells of a constant width that start at zero velocity")

    # columns of the file, counted from 1 as in the paper
    columns_of_atomic_number = {6: 21, 8: 20, 14: 19, 16: 18, 20: 17, 22: 8, 26: 16, 27: 15, 28: 14}
    column_ni56 = 13
    column_ni = 14
    column_co56 = 15
    column_fe = 16
    column_temperature = 12
    radiation_constant = 4.0 * get_artis_constant("STEBO") / get_artis_constant("CLIGHT")

    modelfolder.mkdir(parents=True, exist_ok=True)
    with (modelfolder / "model.txt").open("w", encoding="utf-8") as modelfile:
        modelfile.write(f"{len(rows)}\n{t_model_days}\n")
        modelfile.write("#inputcellid vel_r_max_kmps logrho X_Fegroup X_Ni56 X_Co56 X_Fe52 X_Cr48 q\n")
        for index, row in enumerate(rows):
            vel_r_max_kmps = (index + 1) * shell_width_kmps
            logrho = math.log10(row[10])
            x_fegroup = row[column_ni - 1] + row[column_co56 - 1] + row[column_fe - 1]
            x_ni56 = row[column_ni56 - 1]
            x_co56 = row[column_co56 - 1]
            q_erg_per_g = radiation_constant * row[column_temperature - 1] ** 4 / row[10]
            modelfile.write(
                f"{index + 1:4d} {vel_r_max_kmps:.7e} {logrho:.7e} {x_fegroup:.7e} {x_ni56:.7e} {x_co56:.7e} "
                f"{0.0:.7e} {0.0:.7e} {q_erg_per_g:.7e}\n"
            )

    with (modelfolder / "abundances.txt").open("w", encoding="utf-8") as abundances_file:
        for index, row in enumerate(rows):
            massfracs = [0.0] * 30
            for atomic_number, column in columns_of_atomic_number.items():
                massfracs[atomic_number - 1] = row[column - 1]
            if sum(massfracs) > 1.001:
                sys.exit(f"Shell {index + 1} of {toy_model_path} has a sum of the mass fractions above 1.001")
            abundances_file.write(f"{index + 1} " + " ".join(f"{massfrac:.7e}" for massfrac in massfracs) + "\n")

    print(f"Wrote model.txt and abundances.txt of toy06 with {len(rows)} shells at {t_model_days} d into {modelfolder}")


def main() -> None:
    """Run the subcommand of the command line."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--download-folder",
        type=Path,
        default=DEFAULT_DOWNLOAD_FOLDER,
        help="the folder of the downloaded files of the data repository (default: %(default)s)",
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    parser_makemodel = subparsers.add_parser("makemodel", help="write model.txt and abundances.txt of toy06")
    parser_makemodel.add_argument("modelfolder", type=Path)

    comparison_parsers = [
        subparsers.add_parser("published", help="compare a model folder with the published ARTIS results of toy06"),
        subparsers.add_parser("folders", help="compare the model folder with the reference model folder"),
    ]
    comparison_parsers[0].add_argument("modelfolder", type=Path)
    comparison_parsers[1].add_argument("modelfolder", type=Path)
    comparison_parsers[1].add_argument("reference_modelfolder", type=Path)
    for comparison_parser in comparison_parsers:
        comparison_parser.add_argument(
            "--epochs",
            nargs="+",
            default=["5", "peak", "50"],
            help="the times [days] of the spectra. 'peak' is the time of the maximum reference luminosity "
            "(default: %(default)s, the epochs of the figures 11 and 12 of the paper that the published ARTIS "
            "results cover)",
        )
        comparison_parser.add_argument(
            "--wavelength-range",
            nargs=2,
            type=float,
            default=[3000.0, 10000.0],
            metavar=("MIN", "MAX"),
            help="the wavelength range [Angstrom] of the spectra (default: %(default)s, the range of the figures)",
        )
        comparison_parser.add_argument(
            "--print-each-time", action="store_true", help="print the luminosities at each time of the light curve"
        )

    args = parser.parse_args()
    if args.subcommand == "makemodel":
        write_toy06_model(args.modelfolder, args.download_folder)
        return

    if args.subcommand == "published":
        print(f"Model: {args.modelfolder}")
        print("Reference: the published ARTIS results of toy06 of Blondin et al. (2022)")
        reference_lightcurve = read_published_lightcurve(
            download_data1_file("lbol_edep_toy06_artis.txt", args.download_folder)
        )
        reference_spectra = read_published_spectra(download_data1_file("spectra_toy06_artis.txt", args.download_folder))
    else:
        print(f"Model: {args.modelfolder}")
        print(f"Reference: {args.reference_modelfolder}")
        reference_timesteps = get_timesteps_with_light_of_whole_model(args.reference_modelfolder)
        reference_lightcurve = read_artis_lightcurve(args.reference_modelfolder, reference_timesteps)
        reference_spectra = read_artis_spectra(args.reference_modelfolder, reference_timesteps)

    model_timesteps = get_timesteps_with_light_of_whole_model(args.modelfolder)
    compare_lightcurves(
        reference_lightcurve, read_artis_lightcurve(args.modelfolder, model_timesteps), args.print_each_time
    )
    compare_spectra(
        reference_spectra,
        read_artis_spectra(args.modelfolder, model_timesteps),
        reference_lightcurve,
        args.epochs,
        args.wavelength_range[0],
        args.wavelength_range[1],
    )


if __name__ == "__main__":
    main()
