# Compound files

The Shimadzu loader reads its data through `JuChrom.CompoundFiles`, a read-only reader for
Microsoft compound files (OLE2 or structured storage files). It is not exported; load it
with `using JuChrom.CompoundFiles` to inspect such files directly:

```julia
using JuChrom
using JuChrom.CompoundFiles

cf = CompoundFile("run.qgd")
streams(cf)  # paths of all streams
bytes = readstream(cf, "GCMS Raw Data/TIC Data")
```

```@docs
JuChrom.CompoundFiles
JuChrom.CompoundFiles.CompoundFile
JuChrom.CompoundFiles.isolefile
JuChrom.CompoundFiles.streams
JuChrom.CompoundFiles.hasstream
JuChrom.CompoundFiles.readstream
```
