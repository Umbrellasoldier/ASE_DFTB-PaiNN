#!/usr/bin/env python3
"""
将旧版 output/YYYYMMDD_HHMMSS_<task>/ 目录迁移到新版 output/YYYYMMDD/YYYYMMDD_HHMMSS_<task>/。

默认仅预览迁移计划；显式传入 --apply 后才执行真实移动。
"""

import argparse
import re
import shutil
import sys
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
_SRC_DIR = _SCRIPT_DIR.parent
_REPO_ROOT = _SRC_DIR.parent
_LEGACY_OUTPUT_RE = re.compile(r'^(?P<date>\d{8})_\d{6}_.+')


def find_legacy_output_moves(output_root):
    """返回 output 根目录下旧布局目录及其目标路径。"""
    root = Path(output_root).resolve()
    moves = []
    for entry in sorted(root.iterdir(), key=lambda path: path.name):
        if not entry.is_dir():
            continue
        match = _LEGACY_OUTPUT_RE.match(entry.name)
        if not match:
            continue
        target = root / match.group('date') / entry.name
        moves.append((entry, target))
    return moves


def migrate_legacy_output_dirs(output_root, apply=False, stream=None):
    """迁移旧输出目录；默认 dry-run。"""
    stream = stream or sys.stdout
    moves = find_legacy_output_moves(output_root)
    summary = {
        'planned': len(moves),
        'moved': 0,
        'skipped_existing': 0,
    }

    mode = '执行迁移' if apply else '预览迁移（dry-run）'
    print(f'{mode}：{Path(output_root).resolve()}', file=stream)

    if not moves:
        print('未发现符合旧命名规则的顶层输出目录。', file=stream)
        return summary

    for source, target in moves:
        if target.exists():
            summary['skipped_existing'] += 1
            print(f'SKIP 已存在: {source} -> {target}', file=stream)
            continue

        verb = 'MOVE' if apply else 'PLAN'
        print(f'{verb} {source} -> {target}', file=stream)
        if apply:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(source), str(target))
            summary['moved'] += 1

    print(
        '汇总: planned={planned}, moved={moved}, skipped_existing={skipped_existing}'.format(**summary),
        file=stream,
    )
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description='将旧版 output 目录布局迁移到按日期分层的新布局')
    parser.add_argument(
        '--output-root',
        default=str(_REPO_ROOT / 'output'),
        help='output 根目录；默认使用仓库下的 output/',
    )
    parser.add_argument(
        '--apply',
        action='store_true',
        help='执行真实迁移；默认仅预览即将移动的目录',
    )
    args = parser.parse_args(argv)

    output_root = Path(args.output_root).resolve()
    if not output_root.is_dir():
        print(f'错误：output 根目录不存在：{output_root}', file=sys.stderr)
        return 1

    migrate_legacy_output_dirs(output_root, apply=args.apply)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
