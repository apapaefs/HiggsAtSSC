"""Make the single-experiment mock calendar from CMS Open Data records 1050, 1053 and 1054."""
import argparse
import calendar
import csv
import json
from collections import defaultdict
from datetime import date, datetime, timedelta
from decimal import Decimal
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
CMS_YEARS = (2010, 2011, 2012)
DESIGN_YEAR = 10.0  # usable fb^-1 per mature season


def read_cern_files(directory):
    """Sum the recorded inverse microbarns in validated luminosity sections by date."""
    daily = defaultdict(Decimal)
    for year in CMS_YEARS:
        filenames = ([f"{year}lumibyls.csv"] if year == 2010 else
                     [f"{year}lumibyls_hfoc.csv", f"{year}lumibyls_pxl.csv"])
        sections = {}
        for filename in filenames:
            # Load HF first. Where both cover the same (run, LS), CMS recommends pixel.
            with (directory / filename).open() as stream:
                stream.readline()
                header = next(csv.reader([stream.readline().strip().lstrip("#")]))
                if "recorded(/ub)" not in header:
                    raise ValueError(f"Unexpected luminosity units in {filename}")
                reader = csv.reader(line for line in stream if line.strip() and not line.startswith("#"))
                for row in reader:
                    run, ls = (item.split(":")[0] for item in row[:2])
                    day = datetime.strptime(row[2].split()[0], "%m/%d/%y").date()
                    sections[(run, ls)] = day, Decimal(row[header.index("recorded(/ub)")])
        for day, recorded in sections.values():
            daily[day] += recorded / Decimal(10**9)
    return {day: float(value) for day, value in sorted(daily.items())}


def read_daily(path):
    with path.open() as stream:
        return {date.fromisoformat(row["cms_date"]): float(row["recorded_fb_inverse"])
                for row in csv.DictReader(stream)}


def calculate(daily, first_year):
    totals = [sum(value for day, value in daily.items() if day.year == year) for year in CMS_YEARS]
    relative = [DESIGN_YEAR * value / totals[-1] for value in totals]
    # Alternative seasonal integrals. The assumed peak fraction increases linearly
    # between successive year-end values over 10^7 effective seconds in each year.
    peaks = [0.0, 0.01, 0.10, 1.0]
    slower = [DESIGN_YEAR * (a + b) / 2 for a, b in zip(peaks[:-1], peaks[1:])]
    rows = []
    cumulative = [0.0, 0.0]
    for i, cms_year in enumerate(CMS_YEARS):
        year = first_year + i
        # Actual running days all fall outside February. Transfer by month and
        # day, so shutdowns survive moving to years with a different leap day.
        season = {(day.month, day.day): value for day, value in daily.items() if day.year == cms_year}
        start = date(year, 1, 1)
        n_days = 366 if calendar.isleap(year) else 365
        if (2, 29) in season and n_days == 365:
            raise ValueError("Cannot map a productive leap day onto a non-leap year")
        for j in range(n_days):
            day = start + timedelta(days=j)
            recorded = season.get((day.month, day.day), 0.0)
            increments = [recorded / totals[i] * target for target in (relative[i], slower[i])]
            cumulative = [previous + increment for previous, increment in zip(cumulative, increments)]
            rows.append((day, cms_year, recorded, increments[0], cumulative[0], increments[1], cumulative[1]))
    return rows


def milestones(rows, column, targets):
    marks = []
    for probability, threshold in targets:
        freeze = next(row[0] for row in rows if row[column] >= threshold)
        ready = freeze + timedelta(days=16)
        seminar = next(d for year in (ready.year, ready.year + 1)
                       for d in (date(year, 7, 4), date(year, 12, 13)) if d >= ready)
        marks.append((probability, threshold, freeze, seminar))
    return marks


def save_figure(rows, targets, output):
    days = [row[0] for row in rows]
    fig, ax = plt.subplots(figsize=(7.65, 3.9), layout="constrained")
    for col, label, color in ((4, "CMS running profile, scaled to the SSC", "#1f5b82"),
                              (6, "Slower SSC start", "#a04b35")):
        ax.step(days, [row[col] for row in rows], where="post", lw=2, color=color, label=label)
        for _, _, day, _ in milestones(rows, col, targets):
            # Mark the end of the first recorded day above the target.
            ax.plot(day, next(row[col] for row in rows if row[0] == day), "o", color=color, ms=5)
    for power, threshold in targets:
        ax.axhline(threshold, color="#626970", lw=.95, ls="--", zorder=0)
        ax.annotate(f"{power:.0%} discovery probability", (days[8], threshold),
                    xytext=(0, 3), textcoords="offset points", fontsize=8, color="#353d42")
    ax.set_xlim(days[0], days[-1])
    ax.set_ylim(0, 13.6)
    ax.set_ylabel(r"Cumulative SSC luminosity [fb$^{-1}$]")
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)
    fig.savefig(output / "ssc-mock-luminosity.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first-year", type=int, default=2003)
    parser.add_argument("--output", type=Path, default=HERE)
    parser.add_argument("--reach", type=Path, default=HERE / "inclusive-four.json",
                        help="Combined diphoton and four-lepton discovery exposures")
    parser.add_argument("--cms-files", type=Path, help="Cross-check the bundled daily series against the five original CERN CSV files")
    args = parser.parse_args()
    crossings = json.loads(args.reach.read_text())["crossings"]
    targets = [(row["target_power"], row["luminosity_fb_inverse"]) for row in crossings]
    daily = read_daily(HERE / "cms-run1-daily.csv")
    if args.cms_files and read_cern_files(args.cms_files) != daily:
        raise ValueError("Raw CMS luminosity sections disagree with the bundled daily values")
    rows = calculate(daily, args.first_year)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "ssc-mock-luminosity.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["ssc_date", "cms_season", "cms_certified_daily_fb_inv", "cms_scaled_daily_fb_inv",
                         "cms_scaled_cumulative_fb_inv", "slower_ssc_daily_fb_inv", "slower_ssc_cumulative_fb_inv"])
        for day, season, *luminosities in rows:
            writer.writerow([day, season, *(f"{value:.12f}" for value in luminosities)])
    save_figure(rows, targets, args.output)
    for col, label in ((4, "CMS-scaled"), (6, "Slower SSC")):
        for power, threshold, freeze, seminar in milestones(rows, col, targets):
            print(f"{label}, {power:.0%}, {threshold:.3f} fb^-1: data {freeze}, seminar {seminar}")


if __name__ == "__main__":
    main()
