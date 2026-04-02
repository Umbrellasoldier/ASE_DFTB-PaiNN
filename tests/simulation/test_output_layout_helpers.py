import io

from scripts import batch_ts_freq, migrate_output_layout


def test_create_batch_dir_uses_date_partition(tmp_path):
    repo_root = tmp_path / 'repo'
    batch_dir = batch_ts_freq._create_batch_dir(str(repo_root), echo=False)

    assert batch_dir.startswith(str(repo_root / 'output'))
    assert (repo_root / 'output').is_dir()
    assert batch_dir.split('/')[-2].isdigit()
    assert batch_dir.split('/')[-1].endswith('_batch')


def test_find_legacy_output_moves_only_matches_flat_timestamp_dirs(tmp_path):
    output_root = tmp_path / 'output'
    output_root.mkdir()
    legacy = output_root / '20260401_153012_workflow'
    legacy.mkdir()
    nested_date = output_root / '20260401'
    nested_date.mkdir()
    (output_root / 'manual_notes').mkdir()

    moves = migrate_output_layout.find_legacy_output_moves(output_root)

    assert moves == [
        (
            legacy.resolve(),
            (output_root / '20260401' / '20260401_153012_workflow').resolve(),
        )
    ]


def test_migrate_legacy_output_dirs_defaults_to_dry_run(tmp_path):
    output_root = tmp_path / 'output'
    output_root.mkdir()
    legacy = output_root / '20260401_153012_workflow'
    legacy.mkdir()
    stream = io.StringIO()

    summary = migrate_output_layout.migrate_legacy_output_dirs(output_root, stream=stream)

    assert summary == {'planned': 1, 'moved': 0, 'skipped_existing': 0}
    assert legacy.is_dir()
    assert not (output_root / '20260401' / legacy.name).exists()
    assert 'PLAN' in stream.getvalue()


def test_migrate_legacy_output_dirs_apply_moves_and_skips_existing(tmp_path):
    output_root = tmp_path / 'output'
    output_root.mkdir()
    move_me = output_root / '20260401_153012_workflow'
    skip_me = output_root / '20260402_090000_batch'
    move_me.mkdir()
    skip_me.mkdir()
    target_dir = output_root / '20260402'
    target_dir.mkdir()
    (target_dir / skip_me.name).mkdir()
    stream = io.StringIO()

    summary = migrate_output_layout.migrate_legacy_output_dirs(output_root, apply=True, stream=stream)

    assert summary == {'planned': 2, 'moved': 1, 'skipped_existing': 1}
    assert not move_me.exists()
    assert (output_root / '20260401' / move_me.name).is_dir()
    assert skip_me.is_dir()
    assert 'MOVE' in stream.getvalue()
    assert 'SKIP 已存在' in stream.getvalue()
