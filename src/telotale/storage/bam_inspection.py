"""Discover BAM inputs and combine sampled external-tool observations."""
from pathlib import Path
import shutil
import subprocess
from telotale.infrastructure.external_tools.inspection import bam_has_mapped_reads, bam_has_modified_base_tags
from telotale.infrastructure.system.cancellation import WorkflowCancelled
from telotale.storage.inputs import input_files


def inspect_bam_directory(bam_path, max_files=3, methylation_read_limit=1000, *,
                          executor=None, check_cancelled=None, timeout=30):
    """Return sampled alignment/modification state and contextual probe errors.

    True means observed, False means a completed probe found none, and None
    means at least one required probe failed or timed out. Modification absence
    applies only to the existing bounded sample, not the entire BAM population.
    """
    result = dict(bam_files=0, is_aligned=None, has_modifications=None, errors=[])
    check = check_cancelled or (lambda: None)
    check()
    if not bam_path:
        return result
    root = Path(bam_path)
    if not root.exists():
        result['errors'].append(f'BAM path does not exist: {bam_path}')
        return result
    bam_files = sorted(input_files(root, ('*.bam',), check_cancelled=check))
    result['bam_files'] = len(bam_files)
    if not bam_files:
        result['errors'].append(f'No BAM files found in: {bam_path}')
        return result
    if not shutil.which('samtools'):
        result['errors'].append('samtools is not available; BAM metadata could not be inspected.')
        return result
    for field, probe in (('is_aligned', lambda path: bam_has_mapped_reads(path,
                            executor=executor, check_cancelled=check, timeout=timeout)),
                         ('has_modifications', lambda path: bam_has_modified_base_tags(path,
                            methylation_read_limit, executor=executor, check_cancelled=check, timeout=timeout))):
        values = []
        for path in bam_files[:max_files]:
            check()
            try:
                values.append(probe(path))
            except WorkflowCancelled:
                raise
            except (OSError, subprocess.SubprocessError, ValueError) as error:
                values.append(None)
                result['errors'].append(f'{path.name}: {field}: {error}')
            if values[-1] is True:
                break
        result[field] = True if True in values else None if None in values else False
    check()
    return result
