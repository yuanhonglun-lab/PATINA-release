from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .pipeline_runner import PipelineRunner, to_jsonable


def main() -> int:
    parser = argparse.ArgumentParser(description='Iterative Annotation Studio backend CLI')
    parser.add_argument('--action', required=True, choices=['build_network', 'run_iteration', 'search_library'])
    parser.add_argument('--config-json', required=True)
    parser.add_argument('--result-json', required=True)
    parser.add_argument('--project-dir', default='')
    args = parser.parse_args()

    cfg = json.loads(Path(args.config_json).read_text(encoding='utf-8-sig'))
    project_dir = Path(args.project_dir) if args.project_dir else None
    runner = PipelineRunner()
    try:
        if args.action == 'build_network':
            result = runner.build_network(project_dir, cfg)
        elif args.action == 'run_iteration':
            result = runner.run_iteration(project_dir, cfg)
        else:
            result = runner.search_library(project_dir, cfg)
        Path(args.result_json).write_text(
            json.dumps(to_jsonable(result), ensure_ascii=False, separators=(',', ':')),
            encoding='utf-8',
        )
        print(f'[IAS-CLI] action={args.action} ok=1 result={args.result_json}', flush=True)
        return 0
    except Exception as exc:
        payload = {
            'ok': False,
            'message': f'{args.action} failed: {exc}',
            'error': str(exc),
        }
        Path(args.result_json).write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding='utf-8')
        print(f'[IAS-CLI] action={args.action} ok=0 error={exc}', flush=True)
        return 1


if __name__ == '__main__':
    sys.exit(main())
