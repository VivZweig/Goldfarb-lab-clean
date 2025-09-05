#!/bin/bash

# Usage: ./rename_raws.sh /path/to/directory user_input

dir="$1"
mod="$2"

# Check if both arguments are provided
if [[ -z "$dir" || -z "$mod" ]]; then
  echo "Usage: $0 /path/to/directory user_input"
  exit 1
fi

# Loop over *.raw files with purely numeric base names
for filepath in "$dir"/*.raw; do
  filename=$(basename "$filepath")
  if [[ "$filename" =~ ^([0-9]+)\.raw$ ]]; then
    base="${BASH_REMATCH[1]}"
    newname="${base}_mod_${mod}_.raw"
    mv "$filepath" "$dir/$newname"
    echo "Renamed: $filename -> $newname"
  fi
done
