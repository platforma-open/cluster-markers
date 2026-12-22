---
"@platforma-open/milaboratories.cluster-markers": patch
"@platforma-open/milaboratories.cluster-markers.workflow": patch
"@platforma-open/milaboratories.cluster-markers.kind": patch
---

Marker calculation requests memory based on the counts table size, with a 4 GiB base plus 3.2 times the input size. Backends without input sizing keep the previous 32 GiB reservation. On supported queues, marker calculation retries up to twice after running out of memory, doubling the request each time.
