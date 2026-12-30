# ajaykhanna.github.io

Personal site of Ajay Khanna, computational chemist and machine learning scientist at Los Alamos National Laboratory (ML interatomic potentials, graph neural networks, molecular dynamics, drug and materials discovery).

Live site: https://ajaykhanna.github.io/

Static HTML served by GitHub Pages, with no build step.

- `index.html`: the homepage. Styles in `site.css`, behavior in `site.js`, the molecule viewer in `molecules.js`.
- `tutorials.html` and `namd_tuts.html`: tutorials.
- `citations.json`: citation counts shown on the homepage. A weekly GitHub Action (`.github/workflows/update-citations.yml`, Mondays) runs `scripts/update-citations.mjs`, which reads the public Google Scholar profile and commits new numbers when they change. It can also be run by hand from the Actions tab.
