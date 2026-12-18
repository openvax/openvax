# OpenVax CLI website

The project site at [openvax.org/openvax/](https://www.openvax.org/openvax/)
explains how the optional CLI combines Magnetar and Vaxrank. The homepage
at [openvax.org](https://www.openvax.org/) is maintained in
[openvax.github.io](https://github.com/openvax/openvax.github.io).

Both project pages load the main site's `assets/site.css` directly. Keep
local styles scoped to the code examples and reading
guide. When the main navigation changes, update both HTML headers here.
The [cloud genomics guide](https://www.openvax.org/openvax/cloud-genomics/)
contains an annotated reading list and proposed storage layout.

The CLI documentation workflow validates PRs and publishes only `site/` from
`main`. Check keyboard navigation, narrow screens and both color schemes.

## Preview and validation

```sh
python3 scripts/check_site.py
python3 -m http.server 8765 --bind 127.0.0.1 --directory site
```

Open `http://127.0.0.1:8765/` and check both pages. The main site's
stylesheet is served from www.openvax.org.
