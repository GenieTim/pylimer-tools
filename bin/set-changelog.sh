#!/bin/sh
# replace a placeholder for next v content with next v content

# setup variables
SCRIPT_DIR=$(cd -P -- "$(dirname -- "$0")" && pwd -P)
PYTHON="${PYTHON:-python3}"
PY_VERSION=$("$PYTHON" "$SCRIPT_DIR/get_version.py" --no-update)

# construct the changelog since the last change
CHANGES=$(npx -y changelog-maker --commit-url="https://github.com/GenieTim/pylimer-tools/commit/{ref}")
# switch to directory with changelog file
cd "$SCRIPT_DIR/../" || exit
EXISTING_CHANGES=$(cat CHANGELOG.md)
EXISTING_CHANGES=$(echo "$EXISTING_CHANGES" | sed "s/# Changelog//g")
printf "# Changelog\n\n## v%s\n%s\n%s" "$PY_VERSION" "$CHANGES" "$EXISTING_CHANGES" >CHANGELOG.md
