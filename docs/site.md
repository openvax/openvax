# OpenVax CLI website

The project site at [openvax.org/openvax/](https://www.openvax.org/openvax/)
explains how the optional CLI combines Magnetar and Vaxrank. The homepage
at [openvax.org](https://www.openvax.org/) is maintained in
[openvax.github.io](https://github.com/openvax/openvax.github.io).

The CLI and cloud genomics guides load the main site’s `assets/site.css`
directly. Keep guide-specific styles in this repository. When the main
navigation changes, update both HTML headers here.
The [cloud genomics guide](https://www.openvax.org/openvax/cloud-genomics/)
contains an annotated reading list and proposed storage layout.

The CLI documentation workflow validates PRs and publishes only `site/` from
`main`. Check keyboard navigation, narrow screens and both color schemes.

## Preview and validation

```sh
python3 scripts/check_site.py
python3 -m http.server 8765 --bind 127.0.0.1 --directory site
```

Open `http://127.0.0.1:8765/` and check all three pages. The main site's
stylesheet is served from www.openvax.org.

## Package atlas

The [package atlas](https://www.openvax.org/openvax/atlas/) lives in
`site/atlas/`. Keep the searchable `packages.json` and static repository
directory in sync. Use `guide` for tools installed from source. Only list
required runtime dependencies in the graph. In particular, calling a program
from the CLI does not make it a required Python dependency.

Run `node --check site/atlas/app.js` and test package search and selection
over HTTP after changes to the map.

### Add or rename a package

1. Confirm the owner, repository, distribution and executable names on the
   public default branch. Check availability before suggesting a PyPI install.
   Link to a working guide during a rename or before publication.
2. Add the package to `site/atlas/packages.json`. Describe its inputs, outputs
   and when to use a neighboring tool. Include the former name in the summary
   so readers can search for it.
3. Compare the base install requirements with the package IDs in the map.
   Exclude extras, developer tools and commands launched as subprocesses.
4. Add the same repository and guide to the static directory in
   `site/atlas/index.html`. Update the visible date, its `datetime` attribute
   and the JSON snapshot together.
5. Run both validation commands above. Test keyboard selection, dependencies
   and guide links at narrow widths. With JavaScript off, open the repository
   directory and verify the new links are available.
