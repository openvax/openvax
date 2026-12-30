# OpenVax

[![CI](https://github.com/openvax/openvax/actions/workflows/checks.yml/badge.svg?branch=main)](https://github.com/openvax/openvax/actions/workflows/checks.yml)
[![Docs](https://img.shields.io/badge/docs-CLI_guide-blue)](https://www.openvax.org/openvax/)
[![Zero core dependencies](https://img.shields.io/badge/core%20deps-stdlib%20only-brightgreen)](https://github.com/openvax/openvax/blob/main/pyproject.toml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](https://github.com/openvax/openvax/blob/main/LICENSE)

The optional `openvax` CLI combines [Magnetar](https://github.com/openvax/magnetar)
for preparing sequencing data with [Vaxrank](https://github.com/openvax/vaxrank)
for ranking vaccine candidates. You can use either tool on its own.

If you have variants, aligned RNA reads and HLA alleles, start with Vaxrank.
If you have sequencing reads, start with Magnetar. Install the CLI if you
want one command that chooses a route from your inputs. Its core uses only
the Python standard library.

See [OpenVax software](https://www.openvax.org/#software) for the whole stack.

## Quick start

Install from this checkout and preview a command without running it.

```sh
python -m pip install -e .
openvax check
openvax explain --vcf somatic.vcf.gz --rna-bam tumor.bam \
  --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' -o ./out
```

Replace `explain` with `run` to execute the selected route. Install the tools
it uses separately.

With a Magnetar manifest, `run` writes a plan by default.

```sh
openvax run --manifest case.yaml --profile site.yaml --run-name baseline -o ./plans
```

Use `openvax estimate` and `openvax status` (or `openvax status --serve` for
the live console) with the returned run directory, and `openvax schedule`,
`openvax report`, or `openvax sample-report` for planning and post-run summaries.
Adding `--submit-workflow` to the manifest command starts a new run and
may provision paid workers. See the [CLI guide](docs/index.md) for details.

## Scripting and shell completion

`openvax explain --json` and `openvax run --dry-run --json` print a route
without executing it. With `openvax run --json`, a manifest delegates JSON
output to Magnetar. Other routes print the route decision on stdout and
send child output to stderr. Check the exit status before using the result.

To enable optional completion for OpenVax commands and flags in Bash,
run the following in the same environment as the CLI.

```sh
python -m pip install argcomplete
eval "$(register-python-argcomplete openvax)"
```

## License

Apache License 2.0.
