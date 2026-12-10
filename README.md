# seismic-waveform-factory

[![codecov](https://codecov.io/gh/Thomas-Ulrich/seismic-waveform-factory/branch/main/graph/badge.svg)](https://codecov.io/gh/Thomas-Ulrich/seismic-waveform-factory)

This repository contains a set of Python scripts for earthquake source modeling
 and synthetic seismogram generation.
It can be used, for example, to generate equivalent multi-CMT solutions and
 produce regional or teleseismic synthetics to compare with observations.

For more details, see the [documentation](https://seismic-waveform-factory.readthedocs.io).

## Automatic FDSN archive selection

Set `general.client` to `auto` in the waveform YAML to discover stations from
regional archives and route waveform requests by network code.

| Networks | Preferred archive |
| --- | --- |
| `BK`, `NC` | Northern California Earthquake Data Center |
| `CI` | Southern California Earthquake Data Center |
| `CN` | Natural Resources Canada |
| `CX`, `GE` | GEOFON, including northern Chile's IPOC network |
| `HA`, `HC`, `HI`, `HL`, `HP`, `HT` | National Observatory of Athens |
| `IV` | INGV, Italy |
| `FR`, `RA`, `GL`, `MQ`, `PF`, `QM`, `WI` | EPOS-France |
| `KO` | Kandilli Observatory, Türkiye |
| `NZ` | GeoNet, New Zealand |

Other networks, including Taiwan's `TW`, use EarthScope. For `NZ`, recent
waveform requests use GeoNet's near-real-time service. To rediscover stations
in an existing run, move the cached `inv_auto.xml` aside before selecting again.
