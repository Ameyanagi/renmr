#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
uv run --no-project --with mkdocs==1.6.1 --with mkdocs-material==9.7.1 mkdocs build --strict
touch target/pages/.nojekyll
