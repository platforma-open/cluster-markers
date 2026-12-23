import { awaitStableState, tplTest } from "@platforma-sdk/test";
import { deepStrictEqual } from "node:assert";
import { resolve } from "node:path";

// Build the workflow first. Rendering a plan requires a backend, but runs no jobs.
tplTest.skipIf(!process.env.PL_ADDRESS)(
  "Cluster markers keeps one CPU and doubles both RAM requests",
  async ({ helper }) => {
    const result = await helper.renderTemplate(
      false,
      {
        type: "from-file",
        path: resolve(
          import.meta.dirname,
          "../../workflow/dist/tengo/tpl/test.requests.test.plj.gz",
        ),
      },
      ["attempts"],
      () => ({}),
    );
    const attempts = await awaitStableState(
      result.computeOutput("attempts", (a) => a?.getDataAsJson()),
      30000,
    );
    const GiB = 2 ** 30;
    const small = 4 * GiB + 16 * 2 ** 20;
    deepStrictEqual(attempts, [
      { cpu: 1, small, large: 36 * GiB },
      { cpu: 1, small: 2 * small, large: 72 * GiB },
      { cpu: 1, small: 4 * small, large: 144 * GiB },
    ]);
  },
);
