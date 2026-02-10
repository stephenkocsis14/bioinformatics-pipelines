#!/usr/bin/env python3
"""
parse_config.py — Parse bash config.sh files into Python dicts.
Usage:
    from lib.parse_config import parse_config
    cfg = parse_config("pipelines/bulk_rnaseq/config.sh")
"""

import re
import os


def parse_config(config_path):
    """Read a bash config.sh file and return a dict of KEY=VALUE pairs.

    Handles:
    - Quoted and unquoted values
    - Inline comments
    - ${VAR} and $VAR substitution from previously parsed values
    - Auto-coercion of int, float, and bool types
    """
    if not os.path.isfile(config_path):
        raise FileNotFoundError(f"Config file not found: {config_path}")

    cfg = {}
    skip_prefixes = ("source", "export", ".", "function", "if", "fi",
                     "for", "done", "case", "esac", "else", "elif", "then")

    with open(config_path, "r") as f:
        for line in f:
            trimmed = line.strip()
            if not trimmed or trimmed.startswith("#"):
                continue
            if any(trimmed.startswith(p) for p in skip_prefixes):
                continue

            # Match KEY=VALUE
            m = re.match(r'^([A-Za-z_][A-Za-z0-9_]*)=(.*)', trimmed)
            if not m:
                continue

            key = m.group(1)
            value = m.group(2)

            # Strip surrounding quotes
            if (value.startswith('"') and value.endswith('"')) or \
               (value.startswith("'") and value.endswith("'")):
                value = value[1:-1]

            # Strip inline comments (simple heuristic)
            value = re.sub(r'\s+#.*$', '', value)

            # Substitute ${VAR} references
            def replace_braced(match):
                ref_key = match.group(1)
                return str(cfg.get(ref_key, ""))

            value = re.sub(r'\$\{([A-Za-z_][A-Za-z0-9_]*)\}', replace_braced, value)

            # Substitute $VAR references
            def replace_plain(match):
                ref_key = match.group(1)
                return str(cfg.get(ref_key, ""))

            value = re.sub(r'\$([A-Za-z_][A-Za-z0-9_]*)', replace_plain, value)

            # Auto-coerce types
            if re.match(r'^-?\d+$', value):
                cfg[key] = int(value)
            elif re.match(r'^-?\d*\.\d+$', value):
                cfg[key] = float(value)
            elif value.lower() in ("true", "false"):
                cfg[key] = value.lower() == "true"
            else:
                cfg[key] = value

    return cfg


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("Usage: python parse_config.py <config.sh>")
        sys.exit(1)
    config = parse_config(sys.argv[1])
    for k, v in sorted(config.items()):
        print(f"{k} = {v!r}")
