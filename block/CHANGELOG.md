# @platforma-open/milaboratories.cluster-markers

## 1.9.4

### Patch Changes

- 0a36f53: Marker calculation requests memory based on the counts table size, with a 4 GiB base plus 3.2 times the input size. Backends without input sizing keep the previous 32 GiB reservation. On supported queues, marker calculation retries up to twice after running out of memory, doubling the request each time.

## 1.4.2

### Patch Changes

- 774cd9b: Release every package through npm trusted publishing (OIDC) so each package's trusted publisher is used before it expires.

## 1.4.1

### Patch Changes

- 85ff486: Update SDK: PlAgDataTable no longer recreates its grid in an endless loop

## 1.4.0

### Minor Changes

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

- d6bce9a: Add a per-cluster / all-clusters scope switch to the marker table.

  The table's Export button writes the table you are looking at, and the cluster
  axis was a sheet — so exporting gave one cluster's markers, without a cluster
  column. The switch beside the cluster picker drops the sheet, putting every
  cluster in the table at once with Cluster as an ordinary column, so Export
  writes the whole result set.

  Each scope keeps its own sorting, filters and column layout. The default is
  per-cluster, which is what the block did before.

## 1.3.1

### Patch Changes

- @platforma-open/milaboratories.cluster-markers.workflow@1.9.1

## 1.3.0

### Minor Changes

- d2368a9: Enable block deduplication and update metadata.

### Patch Changes

- Updated dependencies [d2368a9]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.9.0
  - @platforma-open/milaboratories.cluster-markers.model@1.5.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.6

## 1.2.17

### Patch Changes

- Updated dependencies [78aa7aa]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.9

## 1.2.16

### Patch Changes

- Updated dependencies [b6336c2]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.8

## 1.2.15

### Patch Changes

- 8b7a188: technical release
- 99978bc: technical release
- 84bb66a: technical release
- 89db503: technical release
- Updated dependencies [8b7a188]
- Updated dependencies [99978bc]
- Updated dependencies [84bb66a]
- Updated dependencies [89db503]
  - @platforma-open/milaboratories.cluster-markers.model@1.4.4
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.5
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.7

## 1.2.14

### Patch Changes

- Updated dependencies [bae60fb]
  - @platforma-open/milaboratories.cluster-markers.model@1.4.3
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.6
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.4

## 1.2.13

### Patch Changes

- Updated dependencies [c89e0d9]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.5

## 1.2.12

### Patch Changes

- @platforma-open/milaboratories.cluster-markers.workflow@1.8.4

## 1.2.11

### Patch Changes

- Updated dependencies [f46fd1f]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.3

## 1.2.10

### Patch Changes

- Updated dependencies [4c6b675]
  - @platforma-open/milaboratories.cluster-markers.model@1.4.2
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.3

## 1.2.9

### Patch Changes

- 75d2a9c: Fixed github build
- Updated dependencies [75d2a9c]
  - @platforma-open/milaboratories.cluster-markers.model@1.4.1
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.2
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.2

## 1.2.8

### Patch Changes

- Updated dependencies [b0213cd]
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.1
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.1

## 1.2.7

### Patch Changes

- Updated dependencies [ab44fe9]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.8.0

## 1.2.6

### Patch Changes

- @platforma-open/milaboratories.cluster-markers.workflow@1.7.1

## 1.2.5

### Patch Changes

- Updated dependencies [ae195b9]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.7.0

## 1.2.4

### Patch Changes

- Updated dependencies [42f571e]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.6.0
  - @platforma-open/milaboratories.cluster-markers.model@1.4.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.5.0

## 1.2.3

### Patch Changes

- @platforma-open/milaboratories.cluster-markers.workflow@1.5.2

## 1.2.2

### Patch Changes

- Updated dependencies [f1053ef]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.5.1

## 1.2.1

### Patch Changes

- Updated dependencies [4c10779]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.5.0

## 1.2.0

### Minor Changes

- 5d13c7b: Included arguments to select Fold Change and P-Value cutoffs

### Patch Changes

- Updated dependencies [5d13c7b]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.4.0
  - @platforma-open/milaboratories.cluster-markers.model@1.3.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.4.0

## 1.1.3

### Patch Changes

- Updated dependencies [fc0481c]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.3.0
  - @platforma-open/milaboratories.cluster-markers.model@1.2.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.3.0

## 1.1.2

### Patch Changes

- Updated dependencies [ef9b5a1]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.2.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.2.0

## 1.1.1

### Patch Changes

- 09cb764: Improved visualization
- Updated dependencies [09cb764]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.1.1
  - @platforma-open/milaboratories.cluster-markers.model@1.1.1
  - @platforma-open/milaboratories.cluster-markers.ui@1.1.1

## 1.1.0

### Minor Changes

- c25661f: First version

### Patch Changes

- Updated dependencies [c25661f]
  - @platforma-open/milaboratories.cluster-markers.workflow@1.1.0
  - @platforma-open/milaboratories.cluster-markers.model@1.1.0
  - @platforma-open/milaboratories.cluster-markers.ui@1.1.0
