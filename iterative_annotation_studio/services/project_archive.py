
from __future__ import annotations

import hashlib
import json
import shutil
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Mapping
from zipfile import ZIP_DEFLATED, ZipFile

from .. import APP_NAME
from ..state import AppState, FEATURE_ID_POLICY

PROJECT_EXTENSION = '.mnqproj'
PROJECT_FORMAT = 'MolNetQualifierProject'
PROJECT_SCHEMA_VERSION = 5
RAW_OUTPUT_FOLDER = 'outputs'
STATE_FILENAME = 'state.json'
MANIFEST_FILENAME = 'manifest.json'
STATE_PART_FOLDER = 'state_parts'
STATE_PART_ENCODING = 'jsonl-key-value-v1'

# Schemas 4-5 keep graph/presentation state in a compact state.json and move
# large keyed caches into independently streamed JSONL members.  Schema 5
# introduces the opaque-string Feature-ID contract.
STATE_PART_FIELDS = (
    'spectrum_library',
    'candidate_profiles_by_signal',
    'support_records_by_signal',
    'propagation_edges_by_signal',
    'structure_meta_by_signal',
    'candidate_meta_by_id',
    'candidate_spectra_by_id',
    'runtime_annotation_lookup',
    'runtime_smiles_lookup',
)

RESULT_SUFFIXES = {'.csv', '.tsv', '.json', '.parquet', '.txt'}


def _state_part_path(field: str) -> str:
    return f'{STATE_PART_FOLDER}/{field}.jsonl'


def _write_json(path: Path, value: Any, *, indent: int | None = None) -> None:
    """Write JSON incrementally so callers never materialize a JSON string."""
    with path.open('w', encoding='utf-8', newline='\n') as stream:
        json.dump(
            value,
            stream,
            ensure_ascii=False,
            indent=indent,
            separators=None if indent is not None else (',', ':'),
        )


def _write_state_part(path: Path, field: str, mapping: Mapping[str, Any]) -> int:
    if not isinstance(mapping, dict):
        raise TypeError(f'Project state field {field!r} must be a mapping.')
    for key in mapping:
        if not isinstance(key, str):
            raise TypeError(f'Project state field {field!r} contains a non-string key: {key!r}.')
    path.parent.mkdir(parents=True, exist_ok=True)
    record_count = 0
    with path.open('w', encoding='utf-8', newline='\n') as stream:
        for key in sorted(mapping):
            # Materialize only one Feature-ID record at a time.  The real XP
            # project tops out at about 6 MiB per record, while avoiding the
            # millions of tiny writes produced by json.dump cuts large-project
            # save time substantially.  Sorting nested keys keeps each line
            # deterministic across saves of an unchanged state.
            encoded = json.dumps(
                [key, mapping[key]],
                ensure_ascii=False,
                separators=(',', ':'),
                sort_keys=True,
            )
            stream.write(encoded)
            stream.write('\n')
            record_count += 1
    return record_count


def _is_safe_archive_member_name(name: str) -> bool:
    if not name or name.startswith('/') or '\\' in name or '\x00' in name or ':' in name:
        return False
    return all(part not in {'', '.', '..'} for part in name.split('/'))


def _validated_state_part_specs(manifest: dict, member_names: list[str]) -> list[dict]:
    raw_specs = manifest.get('state_parts')
    if not isinstance(raw_specs, list):
        raise ValueError('Schema 4 project manifests must declare state_parts as a list.')

    specs: list[dict] = []
    seen_fields: set[str] = set()
    seen_paths: set[str] = set()
    for index, raw_spec in enumerate(raw_specs):
        if not isinstance(raw_spec, dict):
            raise ValueError(f'Project state part {index} must be a JSON object.')
        field = raw_spec.get('field')
        path = raw_spec.get('path')
        encoding = raw_spec.get('encoding')
        records = raw_spec.get('records')
        if field not in STATE_PART_FIELDS:
            raise ValueError(f'Project state part {index} has an unsupported field name: {field!r}.')
        expected_path = _state_part_path(field)
        if not isinstance(path, str) or not _is_safe_archive_member_name(path) or path != expected_path:
            raise ValueError(f'Project state part {field!r} has an unsafe or unexpected path: {path!r}.')
        if encoding != STATE_PART_ENCODING:
            raise ValueError(f'Project state part {field!r} uses an unsupported encoding: {encoding!r}.')
        if isinstance(records, bool) or not isinstance(records, int) or records < 0:
            raise ValueError(f'Project state part {field!r} has an invalid record count: {records!r}.')
        if field in seen_fields:
            raise ValueError(f'The project manifest declares duplicate state field {field!r}.')
        if path in seen_paths:
            raise ValueError(f'The project manifest declares duplicate state part path {path!r}.')
        if member_names.count(path) != 1:
            raise ValueError(f'The project archive must contain exactly one member named {path!r}.')
        seen_fields.add(field)
        seen_paths.add(path)
        specs.append({'field': field, 'path': path, 'encoding': encoding, 'records': records})

    missing_fields = set(STATE_PART_FIELDS).difference(seen_fields)
    if missing_fields:
        raise ValueError(f'The project manifest is missing state parts: {sorted(missing_fields)!r}.')

    declared_paths = {spec['path'] for spec in specs}
    for name in member_names:
        if name.startswith(STATE_PART_FOLDER + '/') or name.startswith(STATE_PART_FOLDER + '\\'):
            if not _is_safe_archive_member_name(name) or name not in declared_paths:
                raise ValueError(f'The project archive contains an unsafe or undeclared state part: {name!r}.')
    return specs


def _read_schema_four_payload(zf: ZipFile, manifest: dict, member_names: list[str]) -> dict:
    if member_names.count(STATE_FILENAME) != 1:
        raise ValueError(f'The project archive must contain exactly one member named {STATE_FILENAME!r}.')
    with zf.open(STATE_FILENAME, 'r') as stream:
        payload = json.load(stream)
    if not isinstance(payload, dict):
        raise ValueError('The project state must be a JSON object.')

    specs = _validated_state_part_specs(manifest, member_names)
    for spec in specs:
        field = spec['field']
        if field in payload:
            raise ValueError(f'Project state field {field!r} is duplicated in state.json and a state part.')
        values: Dict[str, Any] = {}
        with zf.open(spec['path'], 'r') as stream:
            for line_number, raw_line in enumerate(stream, start=1):
                if not raw_line.strip():
                    raise ValueError(f'Project state part {field!r} contains a blank record at line {line_number}.')
                try:
                    record = json.loads(raw_line)
                except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                    raise ValueError(
                        f'Project state part {field!r} contains invalid JSON at line {line_number}.'
                    ) from exc
                if not isinstance(record, list) or len(record) != 2 or not isinstance(record[0], str):
                    raise ValueError(
                        f'Project state part {field!r} record {line_number} must be a [string_key, value] pair.'
                    )
                key, value = record
                if key in values:
                    raise ValueError(f'Project state part {field!r} contains duplicate key {key!r}.')
                values[key] = value
        if len(values) != spec['records']:
            raise ValueError(
                f'Project state part {field!r} declares {spec["records"]} records but contains {len(values)}.'
            )
        payload[field] = values
    return payload


def default_project_filename(prefix: str = 'PATINA') -> str:
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    return f'{prefix}_{stamp}{PROJECT_EXTENSION}'


def _iter_output_files(output_dir: Path):
    if not output_dir.exists() or not output_dir.is_dir():
        return
    for path in sorted(output_dir.rglob('*')):
        if not path.is_file():
            continue
        if path.suffix.lower() in RESULT_SUFFIXES:
            yield path


def _extract_members_safely(zf: ZipFile, extract_dir: Path, members: list[str]) -> None:
    root = extract_dir.resolve()
    for name in members:
        target = (extract_dir / name).resolve()
        try:
            target.relative_to(root)
        except ValueError as exc:
            raise ValueError(f'The project archive contains an unsafe path: {name}') from exc
        if name.endswith('/'):
            target.mkdir(parents=True, exist_ok=True)
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        with zf.open(name, 'r') as src, target.open('wb') as dst:
            shutil.copyfileobj(src, dst)


def _project_extract_dir(extract_root: Path, project_path: Path) -> Path:
    """Return a stable cache directory without trusting the project filename."""
    root = extract_root.resolve()
    project_identity = str(project_path.resolve()).casefold().encode('utf-8')
    digest = hashlib.sha256(project_identity).hexdigest()[:24]
    target = root / f'project_{digest}'
    if target.parent.resolve() != root:
        raise ValueError('The resolved project cache directory is outside the extraction root.')
    return target


def _new_staging_extract_dir(extract_root: Path) -> Path:
    """Create an unpredictable extraction directory strictly below extract_root."""
    root = extract_root.resolve()
    staging = Path(tempfile.mkdtemp(prefix='.mnqproj_load_', dir=str(root))).resolve()
    try:
        relative = staging.relative_to(root)
    except ValueError as exc:
        shutil.rmtree(staging, ignore_errors=True)
        raise ValueError('The project staging directory is outside the extraction root.') from exc
    if not relative.parts or len(relative.parts) != 1:
        shutil.rmtree(staging, ignore_errors=True)
        raise ValueError('The project staging directory must be a direct child of the extraction root.')
    return staging


def _publish_staged_extract(staging: Path, final_dir: Path, extract_root: Path) -> None:
    """Publish a fully validated extraction while preserving the prior cache on failure."""
    root = extract_root.resolve()
    if staging.parent.resolve() != root or final_dir.parent.resolve() != root:
        raise ValueError('Project cache publication attempted outside the extraction root.')

    backup_container: Path | None = None
    backup_dir: Path | None = None
    if final_dir.exists():
        is_junction = bool(getattr(final_dir, 'is_junction', lambda: False)())
        if final_dir.is_symlink() or is_junction or not final_dir.is_dir():
            raise ValueError('The existing project cache path is not a safe directory.')
        backup_container = Path(tempfile.mkdtemp(prefix='.mnqproj_previous_', dir=str(root))).resolve()
        if backup_container.parent != root:
            shutil.rmtree(backup_container, ignore_errors=True)
            raise ValueError('The project cache backup directory is outside the extraction root.')
        backup_dir = backup_container / 'cache'
        final_dir.replace(backup_dir)

    published = False
    try:
        staging.replace(final_dir)
        published = True
    except Exception:
        if backup_dir is not None and backup_dir.exists() and not final_dir.exists():
            backup_dir.replace(final_dir)
        raise
    finally:
        if backup_container is not None and backup_container.exists():
            # If publication and rollback both fail, preserve the backup rather
            # than turning an I/O failure into loss of the previous cache.
            if published or backup_dir is None or not backup_dir.exists():
                shutil.rmtree(backup_container, ignore_errors=True)


def save_project_archive(project_path: Path, state: AppState) -> dict:
    project_path = project_path.with_suffix(PROJECT_EXTENSION) if project_path.suffix.lower() != PROJECT_EXTENSION else project_path
    project_path.parent.mkdir(parents=True, exist_ok=True)
    output_dir = Path(state.last_output_dir) if state.last_output_dir else None

    with tempfile.TemporaryDirectory(prefix='mnqproj_') as tmp_dir:
        staging = Path(tmp_dir)
        payload = state.to_payload(enforce_feature_ids=True)
        # Runtime output paths are machine-local.  Bundle the files below, but
        # never persist the source computer's absolute path in a portable
        # project.  The loader binds these fields to the extracted output
        # directory on the destination computer.
        payload['last_output_dir'] = ''
        project_config = dict(payload.get('project_config', {}) or {})
        project_config['OUTPUT_DIR'] = ''
        payload['project_config'] = project_config
        state_part_specs = []
        for field in STATE_PART_FIELDS:
            mapping = payload.pop(field, {})
            part_path = _state_part_path(field)
            record_count = _write_state_part(staging / part_path, field, mapping)
            state_part_specs.append(
                {
                    'field': field,
                    'path': part_path,
                    'encoding': STATE_PART_ENCODING,
                    'records': record_count,
                }
            )
        _write_json(staging / STATE_FILENAME, payload)

        bundled_files = []
        if output_dir and output_dir.exists():
            raw_output_root = staging / RAW_OUTPUT_FOLDER
            for src in _iter_output_files(output_dir):
                rel = src.relative_to(output_dir)
                dst = raw_output_root / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)
                bundled_files.append(str(rel).replace('\\', '/'))

        manifest = {
            'format': PROJECT_FORMAT,
            'schema_version': PROJECT_SCHEMA_VERSION,
            'saved_at': datetime.now().isoformat(timespec='seconds'),
            'app_name': APP_NAME,
            'feature_id_policy': FEATURE_ID_POLICY,
            'state_parts': state_part_specs,
            'bundled_output_dir': output_dir.name if output_dir and output_dir.exists() else '',
            'bundled_files': bundled_files,
        }
        _write_json(staging / MANIFEST_FILENAME, manifest, indent=2)

        tmp_archive = project_path.with_suffix(project_path.suffix + '.tmp')
        with ZipFile(tmp_archive, 'w', compression=ZIP_DEFLATED, compresslevel=6) as zf:
            for file in sorted(staging.rglob('*')):
                if file.is_file():
                    zf.write(file, arcname=str(file.relative_to(staging)).replace('\\', '/'))
        tmp_archive.replace(project_path)

    return {
        'project_path': str(project_path),
        'bundled_output_files': len(bundled_files),
        'bundled_output_dir': str(output_dir) if output_dir and output_dir.exists() else '',
    }


def load_project_archive(project_path: Path, extract_root: Path, *, recompute_layout: bool = False) -> tuple[AppState, dict]:
    if not project_path.exists():
        raise FileNotFoundError(project_path)
    extract_root.mkdir(parents=True, exist_ok=True)
    resolved_extract_root = extract_root.resolve()
    extract_dir = _project_extract_dir(resolved_extract_root, project_path)
    staging_dir = _new_staging_extract_dir(resolved_extract_root)

    try:
        with ZipFile(project_path, 'r') as zf:
            member_names = zf.namelist()
            names = set(member_names)
            if STATE_FILENAME not in names:
                raise ValueError('The project archive does not contain state.json.')
            manifest = {
                'format': PROJECT_FORMAT,
                'schema_version': 1,
                'legacy_manifest_missing': True,
            }
            schema_version = 1
            if MANIFEST_FILENAME in names:
                manifest = json.loads(zf.read(MANIFEST_FILENAME).decode('utf-8'))
                if not isinstance(manifest, dict):
                    raise ValueError('The project manifest must be a JSON object.')
                manifest_format = manifest.get('format')
                if manifest_format not in (None, '', PROJECT_FORMAT):
                    raise ValueError(f'Unsupported project format: {manifest_format!r}.')
                schema_version = manifest.get('schema_version', 1)
                if isinstance(schema_version, bool) or not isinstance(schema_version, int):
                    raise ValueError(f'Invalid project schema version: {schema_version!r}.')
                if schema_version < 1 or schema_version > PROJECT_SCHEMA_VERSION:
                    raise ValueError(
                        f'Unsupported project schema version {schema_version}; '
                        f'this application supports versions 1 through {PROJECT_SCHEMA_VERSION}.'
                    )
            if schema_version in (4, 5):
                if member_names.count(MANIFEST_FILENAME) != 1:
                    raise ValueError(f'The project archive must contain exactly one member named {MANIFEST_FILENAME!r}.')
                payload = _read_schema_four_payload(zf, manifest, member_names)
            else:
                # Schemas 1-3 retain their original monolithic state.json reader.
                payload = json.loads(zf.read(STATE_FILENAME).decode('utf-8'))
            if schema_version >= 5:
                manifest_policy = str(manifest.get('feature_id_policy', '') or '')
                payload_policy = str(payload.get('feature_id_policy', '') or '')
                if manifest_policy != FEATURE_ID_POLICY or payload_policy != FEATURE_ID_POLICY:
                    raise ValueError(
                        'Project Feature-ID policy mismatch: '
                        f'manifest={manifest_policy!r}, state={payload_policy!r}, '
                        f'expected={FEATURE_ID_POLICY!r}.'
                    )
            output_members = [name for name in names if name.startswith(RAW_OUTPUT_FOLDER + '/')]
            if output_members:
                _extract_members_safely(zf, staging_dir, output_members)
            state = AppState.from_payload(
                payload,
                recompute_layout=recompute_layout,
                enforce_feature_ids=True,
                take_payload_ownership=True,
            )

        # Nothing reaches the stable cache path until archive validation,
        # extraction, and state construction have all succeeded.
        _publish_staged_extract(staging_dir, extract_dir, resolved_extract_root)
        restored_output_dir = extract_dir / RAW_OUTPUT_FOLDER
        if restored_output_dir.exists():
            state.last_output_dir = str(restored_output_dir)
            state.project_config['OUTPUT_DIR'] = str(restored_output_dir)
    finally:
        if staging_dir.exists():
            shutil.rmtree(staging_dir, ignore_errors=True)

    return state, {
        'manifest': manifest,
        'project_path': str(project_path),
        'extract_dir': str(extract_dir),
        'restored_output_dir': state.last_output_dir,
    }
