"""Cancellable samtools probes; failed probes stay unknown instead of becoming False."""
import subprocess

from telotale.infrastructure.external_tools.probes import probe_executor
from telotale.infrastructure.system.cancellation import WorkflowCancelled


def _probe_records(bam_file, *, mapped=False, read_limit=None, executor=None,
                   check_cancelled=None, timeout=30):
    command = ['samtools', 'view', *(['-F', '4'] if mapped else []), str(bam_file)]
    with probe_executor(executor, check_cancelled=check_cancelled, timeout=timeout) as runner:
        with runner.managed_process(command, stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, text=True) as process:
            for index, line in enumerate(process.stdout):
                runner.check_cancelled()
                if mapped:
                    return True
                if index >= read_limit:
                    return False
                if '\tMM:Z:' in line or '\tMm:Z:' in line or '\tML:B:' in line:
                    return True
            runner.check_cancelled()
            code = process.wait()
            if code:
                raise OSError(f'samtools could not inspect {bam_file}: {runner.stderr_tail(process)}')
            return False


def bam_has_mapped_reads(bam_file, **options):
    """Stop at the first mapped record; an unsuccessful scan is never a zero count."""
    return _probe_records(bam_file, mapped=True, **options)


def bam_has_modified_base_tags(bam_file, read_limit, **options):
    """Preserve the existing modification-tag sample and clean up early exits."""
    return _probe_records(bam_file, read_limit=read_limit, **options)
