from __future__ import annotations

import argparse
import sys

from .structure_renderer import render_structure_png


def _build_png(smiles: str, width: int, height: int) -> bytes:
    return render_structure_png(smiles, width, height)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument('--smiles', required=True)
    parser.add_argument('--width', type=int, default=320)
    parser.add_argument('--height', type=int, default=220)
    args = parser.parse_args()
    try:
        png = _build_png(args.smiles, args.width, args.height)
    except Exception as exc:
        sys.stderr.write(str(exc))
        return 1
    sys.stdout.buffer.write(png)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
