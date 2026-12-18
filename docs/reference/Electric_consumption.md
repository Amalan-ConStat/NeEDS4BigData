# Electric consumption data

Hebrail and Berard (2012) described data which contains 2,049,280
completed measurements for a house located at Sceaux, France between
December 2006 and November 2010. The log scale minute-averaged current
intensity is selected as the response and the covariates are voltage,
active electrical energy (watt-hour) in the kitchen, the laundry room,
and electric water-heater and an air-conditioner.

## Usage

``` r
Electric_consumption
```

## Format

A data frame with 4 columns and 2,049,280 rows.

- `Intensity`:

  Minute-averaged current intensity

- `Voltage`:

  Voltage

- `EE_Kitchen`:

  Active electrical energy (watt-hour) in the kitchen

- `EE_Laundry`:

  Active electrical energy (watt-hour) in the laundry room

- `EE_WH_AC`:

  Active electrical energy (watt-hour) of electric water-heater and an
  air-conditioner

## Source

Extracted from

Hebrail G, Berard A (2012) Individual Household Electric Power
Consumption. UCI Machine Learning Repository.

Available at: [doi:10.24432/C58K54](https://doi.org/10.24432/C58K54)

## Examples

``` r
nrow(Electric_consumption)
#> [1] 2049280
```
