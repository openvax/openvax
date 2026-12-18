# OpenVax CLI and package atlas

The project site at [openvax.org/openvax/](https://www.openvax.org/openvax/)
explains how the optional CLI combines Magnetar and Vaxrank. The homepage
at [openvax.org](https://www.openvax.org/) is maintained in
[openvax.github.io](https://github.com/openvax/openvax.github.io).

Both project pages load the main site's `assets/site.css` directly. Keep
local styles scoped to the package explorer, code examples and reading
guide. When the main navigation changes, update both HTML headers here.
The [cloud genomics guide](https://www.openvax.org/openvax/cloud-genomics/)
contains an annotated reading list and proposed storage layout.

The Package atlas workflow validates PRs and publishes only `site/` from
`main`. Check keyboard navigation, narrow screens and both color schemes.

- `site/packages.json` holds package roles and the selected dependency graph.
  Its initial edges come from the dated source inventory; package descriptions
  are grounded in the source READMEs inspected during site preparation.
- Update the snapshot date and source inventory when refreshing dependency
  edges. Include optional, third-party, or test dependencies only if the legend
  and explanatory text are expanded accordingly.
- Add/remove packages consistently in the JSON and the static repository
  directory in `index.html`. The checker verifies they agree on repository links.
- Keep package names, planned artifacts, and release rules consistent with the
  repository README and distribution design. Do not imply `openvax` or the
  Docker image has shipped before it has.
- External links go to package repositories, design documents or primary sources.
  The static directory and narrative remain usable without JavaScript.

## Preview and validation

No frontend dependencies or build step are needed. From the repository root:

```sh
python3 scripts/check_site.py
node --check site/app.js
python3 -m http.server 8765 --bind 127.0.0.1 --directory site
```

Open `http://127.0.0.1:8765/`. Check desktop and narrow layouts, keyboard focus,
package selection, dependency/consumer highlighting, searching, empty results,
and the repository directory. Serve over HTTP so package JSON can load.

The Pages workflow uploads only `site/`, never local environments or repository
metadata. Pages uses GitHub Actions as its publishing source. Production
publication is restricted to `main`; pull requests run validation only.
