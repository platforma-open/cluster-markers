---
"@platforma-open/milaboratories.cluster-markers": patch
"@platforma-open/milaboratories.cluster-markers.workflow": patch
"@platforma-open/milaboratories.cluster-markers.kind": patch
---

Marker calculation requests memory from the size of the counts table instead of a fixed 32 GiB, so small datasets start sooner and large ones get the memory they need. A step that runs out of memory now retries up to twice, each time with double the memory.
