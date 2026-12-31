# @platforma-open/milaboratories.cluster-markers.workflow

## 1.9.4

### Patch Changes

- 0a36f53: Marker calculation requests memory based on the counts table size, with a 4 GiB base plus 3.2 times the input size. Backends without input sizing keep the previous 32 GiB reservation. On supported queues, marker calculation retries up to twice after running out of memory, doubling the request each time.

## 1.9.3

### Patch Changes

- 774cd9b: Release every package through npm trusted publishing (OIDC) so each package's trusted publisher is used before it expires.
- Updated dependencies [774cd9b]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.8

## 1.9.2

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

- Updated dependencies [3319e63]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.7

## 1.9.1

### Patch Changes

- Updated dependencies [8ee5a70]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.6

## 1.9.0

### Minor Changes

- d2368a9: Enable block deduplication and update metadata.

## 1.8.9

### Patch Changes

- 78aa7aa: Update to Parquet

## 1.8.8

### Patch Changes

- b6336c2: Make it work with import-sc data

## 1.8.7

### Patch Changes

- 8b7a188: technical release
- 99978bc: technical release
- 84bb66a: technical release
- 89db503: technical release
- Updated dependencies [8b7a188]
- Updated dependencies [99978bc]
- Updated dependencies [84bb66a]
- Updated dependencies [89db503]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.5

## 1.8.6

### Patch Changes

- Updated dependencies [bae60fb]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.4

## 1.8.5

### Patch Changes

- c89e0d9: Support latest Cell Ranger version

## 1.8.4

### Patch Changes

- Updated dependencies [fae48db]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.3

## 1.8.3

### Patch Changes

- f46fd1f: Updated trace

## 1.8.2

### Patch Changes

- 75d2a9c: Fixed github build
- Updated dependencies [75d2a9c]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.2

## 1.8.1

### Patch Changes

- Updated dependencies [b0213cd]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.1

## 1.8.0

### Minor Changes

- ab44fe9: Add batch support

## 1.7.1

### Patch Changes

- Updated dependencies [5ca4a45]
  - @platforma-open/milaboratories.cluster-markers.software@1.6.0

## 1.7.0

### Minor Changes

- ae195b9: Add trace to exports

## 1.6.0

### Minor Changes

- 42f571e: Update SDK packages, minor plot fixes, migrate to PlAgDataTableV2 and expose option for cluster marker overlap filtering

## 1.5.2

### Patch Changes

- Updated dependencies [72dc2fe]
  - @platforma-open/milaboratories.cluster-markers.software@1.5.0

## 1.5.1

### Patch Changes

- f1053ef: chore: update deps

## 1.5.0

### Minor Changes

- 4c10779: Add DEG list exports for functional analysis and filtering

### Patch Changes

- Updated dependencies [4c10779]
  - @platforma-open/milaboratories.cluster-markers.software@1.4.0

## 1.4.0

### Minor Changes

- 5d13c7b: Included arguments to select Fold Change and P-Value cutoffs

### Patch Changes

- Updated dependencies [5d13c7b]
  - @platforma-open/milaboratories.cluster-markers.software@1.3.0

## 1.3.0

### Minor Changes

- fc0481c: Added option to select number of marker genes to be used in visualizations

### Patch Changes

- Updated dependencies [fc0481c]
  - @platforma-open/milaboratories.cluster-markers.software@1.2.0

## 1.2.0

### Minor Changes

- ef9b5a1: Fix sheets per cluster

## 1.1.1

### Patch Changes

- 09cb764: Improved visualization
- Updated dependencies [09cb764]
  - @platforma-open/milaboratories.cluster-markers.software@1.1.1

## 1.1.0

### Minor Changes

- c25661f: First version

### Patch Changes

- Updated dependencies [c25661f]
  - @platforma-open/milaboratories.cluster-markers.software@1.1.0
