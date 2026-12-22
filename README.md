# alonsojbustos.github.io

Personal page, built with Jekyll and published by GitHub Pages.

## Editing

| To change | Edit |
|---|---|
| Publications | `_data/publications.yml` and the two images in `assets/figures/` |
| Links of coauthors | `_data/people.yml` |
| Talks | `_data/talks.yml` |
| Notes | `_data/notes.yml` and the PDF in `files/` |
| About me | `about.md` |
| CV | replace `files/CV.pdf` |
| Menu, profiles | `_data/navigation.yml`, `_data/profiles.yml` |
| Colors, sizes | `assets/css/site.css` |

A new publication needs `NAME.jpg` (720 × 480) and `NAME-full.jpg` (about 2000 px wide), with `figure: NAME`.

## Local preview

    bundle install
    bundle exec jekyll serve -l

The site is at http://localhost:4000.

## Flow on the home page

`assets/js/flow.js` solves the Navier–Stokes–Brinkman equations with a lattice Boltzmann method. Its kernel is `assets/flow/lbm.c`; the compile command is in the first lines. The speed is the constant 430 (steps per second) in `flow.js`.

## Fonts

Latin Modern (GUST Font License) and Academicons (SIL OFL 1.1), reduced to the characters used here.
