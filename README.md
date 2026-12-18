# Storm Pulse Through the Sespe Creek Stream Network

GEOG 576 final project by Deanna Fordyce. I analyzed the February 4–7, 2025 storm in the Sespe Creek watershed. The animation shows how the modeled storm pulse moves downstream alongside observed discharge and hourly rainfall.

## How to view the project

Open `index.html` in a browser to view the full report, figures, results, and animation.

## How to rebuild the report

After downloading the files, create two folders next to `index.qmd`:

- `data`: put `event_with_effective_precipitation.csv` and `report_inputs.rds` here.
- `outputs`: put `sespe_storm_pulse.gif` and `sespe_storm_still.png` here.

Open `index.qmd` in RStudio and click Render. The `.R` scripts document how the hourly event data, network routing, and animation were produced.
