# User guide and workflow map generators

The Word user guide at the repository root, `rnaseq-flow_User_Guide.docx`, is
**generated, not hand-edited**. Any manual edit to the `.docx` will be lost the
next time it is rebuilt. Edit `build_user_guide.js` instead and regenerate.

The same goes for `workflow_map.svg` and `workflow_map.png`, which
`build_map.js` draws from the model inside `../overview.html`. Edit the model
there. CI regenerates the SVG and fails if the committed one differs.

## Files

| File | Purpose |
|---|---|
| `build_user_guide.js` | The generator. Defines the whole document as a `children` array and writes `../rnaseq-flow_User_Guide.docx`. |
| `build_map.js` | Writes `../workflow_map.svg`, and `../workflow_map.png` with `--png`. The SVG needs nothing installed. |
| `package.json` | Declares the two dependencies: `docx` for the guide and `@resvg/resvg-js` for the PNG. |
| `package-lock.json` | Pins the exact version of each. |

The guide reads the pipeline logo from `../assets/multiqc_logo.png`, the map from
`../workflow_map.png` and the version from `../nextflow.config`.

## Regenerating the document

Requires [Node.js](https://nodejs.org/) (18 or newer).

```bash
cd docs
npm ci               # one-time: installs the pinned versions into docs/node_modules/
npm run build        # rebuilds the map, then ../rnaseq-flow_User_Guide.docx
```

`npm run build` runs `build_map.js --png` and then `build_user_guide.js`, in that
order because the guide embeds the PNG. `npm run build:map` and
`npm run build:guide` run one of them alone. Each script prints the path it wrote.

## Editing the content

The document body is built by pushing elements onto the `children` array.
Helper functions cover the common cases:

| Helper | Produces |
|---|---|
| `H1(t)`, `H2(t)`, `H3(t)` | Heading paragraphs (also drive the table of contents and outline) |
| `P(text, opts)` | A body paragraph; `text` may be a string or an array of `TextRun`s |
| `BOLD(t)`, `PLAIN(t)`, `CODEINLINE(t)` | Inline runs for mixed-formatting paragraphs |
| `bullet(text)` | A bulleted list item |
| `codeBlock(lines)` | A shaded, monospaced code block from an array of lines |
| `note(text)` | A highlighted "Note" callout box |
| `table(widths, rows)` | A bordered table; first row is the header. `widths` are column widths in DXA (twips); they should sum to `CONTENT_W` (9360) |
| `spacer()` | A small vertical gap |

To add a section, insert the relevant `children.push(...)` calls in document
order. Page-level styling (fonts, heading colours, margins, header/footer) lives
in the `new Document({...})` block near the end of the file.

## Notes

- `node_modules/` should not be committed; `npm install` recreates it.
- `package-lock.json` pins `docx` so the layout does not move between rebuilds.
  Bump it deliberately and re-check the rendered output if you upgrade.
- After regenerating, open the `.docx` once in Word/LibreOffice and accept the
  "update fields" prompt so the table of contents and page numbers refresh.
