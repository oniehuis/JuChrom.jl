# Shimadzu MS

Pass the path of the Shimadzu GC/MS data file itself (for example `run.qgd`); the loader
does not search directories. These streams of the file are read:

| Stream | Required when |
| --- | --- |
| `GCMS Raw Data/MS Raw Data` | `mode=:ms` |
| `GCMS Raw Data/Retention Time` | `mode=:tic` |
| `GCMS Raw Data/TIC Data` | `mode=:tic` |

```julia
using JuChrom
using JuChrom.ShimadzuMSLoader

mss = load(ShimadzuMS("run.qgd"; mode=:ms))
tic = load(ShimadzuMS("run.qgd"; mode=:tic))
```

`mode=:ms` returns a `MassScanSeries`; `mode=:tic` returns a `ChromScanSeries`.
Retention times are in milliseconds, and intensities have no unit. Sample, acquisition,
instrument, and user metadata are currently empty.

Shimadzu data files are Microsoft compound files (also called OLE2 or structured storage
files). JuChrom reads them with its own Julia reader, written from Microsoft's published
[Compound File Binary File Format specification \[MS-CFB\]](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-cfb/53989ce4-7b05-4f8d-829b-d08d6148375b). See
[Compound files](../internals/compoundfiles.md) for the reader itself.

```@docs
JuChrom.ShimadzuMSLoader.ShimadzuMSLoaderSpec
JuChrom.ShimadzuMSLoader.ShimadzuMS
JuChrom.ShimadzuMSLoader.load(::JuChrom.ShimadzuMSLoader.ShimadzuMSLoaderSpec{JuChrom.ShimadzuMSLoader.ShimadzuMSv1})
```
