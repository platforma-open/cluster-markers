# @platforma-open/milaboratories.cluster-markers.kind

## 1.0.2

### Patch Changes

- 0a36f53: Marker calculation requests memory based on the counts table size, with a 4 GiB base plus 3.2 times the input size. Backends without input sizing keep the previous 32 GiB reservation. On supported queues, marker calculation retries up to twice after running out of memory, doubling the request each time.

## 1.0.1

### Patch Changes

- 3319e63: Adopt the block-tools structure, add the block kind, and move the model to
  BlockModelV3.

  The block gains an init-params contract — the cluster annotation, the
  top-markers count, the two significance thresholds and the specificity mode —
  so a project template can create it pre-configured, and `platforma` replaces
  `model` as the model's export. Persisted settings carry over unchanged through
  the legacy upgrader, and the args the workflow reads are the same keys as
  before, so existing projects do not go stale.

  Also a full SDK upgrade: model 1.49 to 1.83, workflow-tengo 5.7 to 6.11 and
  tengo-builder 2.4 to 4.1.
