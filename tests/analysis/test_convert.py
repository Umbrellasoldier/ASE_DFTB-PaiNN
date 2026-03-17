import sys

import pytest

import analysis.convert as convert


def test_convert_main_rejects_missing_file(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['prog', 'missing.traj', '--format', 'xyz'])
    with pytest.raises(SystemExit, match='1'):
        convert.main()


def test_convert_main_rejects_unsupported_format(tmp_path, monkeypatch):
    traj = tmp_path / 'traj.traj'
    traj.write_text('stub', encoding='utf-8')
    monkeypatch.setattr(sys, 'argv', ['prog', str(traj), '--format', 'nope'])
    with pytest.raises(SystemExit, match='1'):
        convert.main()


def test_convert_main_builds_default_output_and_calls_ase(tmp_path, monkeypatch):
    import ase.io as ase_io

    traj = tmp_path / 'traj.traj'
    traj.write_text('stub', encoding='utf-8')
    calls = {}

    def fake_read(path, index=None):
        calls['read'] = (path, index)
        return ['frame1', 'frame2']

    def fake_write(path, atoms_list, format=None):
        calls['write'] = (path, atoms_list, format)
        with open(path, 'w', encoding='utf-8') as handle:
            handle.write('converted')

    monkeypatch.setattr(ase_io, 'read', fake_read)
    monkeypatch.setattr(ase_io, 'write', fake_write)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['prog', str(traj), '--format', 'xyz', '--skip', '2'])

    convert.main()

    assert calls['read'] == (str(traj), '2:')
    assert calls['write'][0] == 'traj_xyz.xyz'
    assert calls['write'][2] == 'xyz'
    assert (tmp_path / 'traj_xyz.xyz').is_file()
