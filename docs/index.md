# OpenVax CLI guide

OpenVax chooses a route from your inputs and shows the commands it will run.
You can inspect any route with just Python 3.11 or later and the core package.

## Install and inspect

From the root of this checkout, install the CLI in your active environment.

```sh
python -m pip install -e .
openvax guide
openvax check
openvax explain --vcf somatic.vcf.gz --rna-bam tumor.bam \
  --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' -o ./out
```

`explain` and `run --dry-run` preview the commands without starting a job.
Add `--json` to inspect the plan programmatically. Use `openvax run` with the
same inputs when ready. Plans can include file paths and command arguments.
Redact sensitive values before sharing them.

## Choose a route

| Starting point | What OpenVax asks the other tools to do |
| --- | --- |
| Called variants, RNA evidence and HLA alleles | Run [Vaxrank](https://github.com/openvax/vaxrank) directly. |
| Called variants plus DNA alignments or raw RNA reads | Reuse existing calls and request the `mhc-rna` preset from Magnetar by default. |
| Raw sequencing or a vendor delivery | Delegate preparation and ranking to `magnetar run`. |
| A [patient manifest](https://github.com/openvax/magnetar/blob/main/docs/manifests.md) | Request `magnetar workflow build` and `magnetar finalize`. Add `--reconcile-vcfs` to request consensus. |

`--skip-ngs` forces the direct route and ignores raw inputs. For the complete
flag list, see `openvax run --help`. For worked examples, see the
[quick start](../README.md#quick-start).

## Name and inspect a workflow

Use a short description with `--run-name` on Magnetar routes. Direct Vaxrank
commands stay unchanged. A manifest can also use `--profile site.yaml`.
An explicit `--backend` overrides that site's backend.

```sh
openvax run --manifest case.yaml --profile site.yaml --run-name baseline --output ./plans --dry-run
openvax ngs workflow build --manifest case.yaml --profile site.yaml --run-name baseline --output ./plans
```

The first command previews the route without writing files. The second
writes a local plan. Use the directory containing the returned
`workflow_spec.json` as `RUN_DIR` below.

```sh
openvax estimate "$RUN_DIR" --rates site-rates.json --json
openvax status "$RUN_DIR" --html
openvax status "$RUN_DIR" --watch --html
```

Open `status.html` in that directory. The dashboard tracks a generated
workflow driver. It cannot reconstruct earlier custom jobs. The estimate
uses site-supplied durations and prices. Missing values remain unknown.
See [Magnetar's execution guide](https://github.com/openvax/magnetar/blob/main/docs/execution-and-storage.md)
and the [cloud genomics guide](https://www.openvax.org/openvax/cloud-genomics/).

For a reviewed manifest with worker storage already configured, add
`--submit-workflow` to `openvax run --manifest …` to submit a fresh plan
via runplz. This can provision paid machines. Check that the workers
can exchange files and deliver the results to the run directory first.
Each named build gets a new ID. To use an existing plan, run its saved
driver directly and use `openvax ngs finalize` after verifying delivery.

OpenVax checks the directory and run ID returned by Magnetar. Named and
profile-based manifest routes require a completed status before ranking.
Without submission, a new plan remains incomplete and `openvax run`
returns a nonzero status with follow-up commands. Use the build command
above when you only want a plan. If your Magnetar lacks these commands,
upgrade it before retrying. OpenVax never silently drops requested options.

## Check dependencies and versions

The [optional extras](../pyproject.toml) declare the install requirements.
Use `python -m pip install -e '.[vaxrank]'` for direct ranking (Vaxrank
3.131.0 or later and MHCflurry). The `ngs` extra adds Magnetar 0.1.0 or
later. The `all` extra combines both. Magnetar manages its own optional
backends and external tools.

`openvax check --json` reports which executables or Python modules it can
find. Execution requires the selected commands on `PATH`. The check does
not validate every downstream option or version. Use `openvax ngs doctor`
to inspect Magnetar's environment and see its
[documentation](https://github.com/openvax/magnetar/blob/main/docs/index.md)
for tool versions and workflow configuration.

The [OpenVax2 pipeline guide](pipeline.md) describes the older combined CLI.
Its preparation commands now live in Magnetar.
