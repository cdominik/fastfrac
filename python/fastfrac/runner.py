# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Starting the Fortran builder from the GUI (QProcess): progress, cancel, result."""
import os
import shutil

from PySide6.QtCore import QObject, QProcess, QProcessEnvironment, Signal

HERE = os.path.dirname(os.path.abspath(__file__))


def find_builder():
    """bin/fastfrac: $FASTFRAC_BIN, the repository's bin/ next to python/, or PATH."""
    cands = [os.environ.get('FASTFRAC_BIN'), os.path.join(HERE, '..', '..', 'bin', 'fastfrac'), shutil.which('fastfrac')]
    for c in cands:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return os.path.abspath(c)
    return None


class BuildJob(QObject):
    """One run of bin/fastfrac. Signals: progress(done, total, text), stage(text),
    finished(ok, message, outdir)."""
    progress = Signal(int, int, str)
    stage = Signal(str)
    finished = Signal(bool, str, str)

    def __init__(self, args, outdir, threads, parent=None):
        super().__init__(parent)
        self.args, self.outdir, self.threads = list(args), outdir, threads
        self.proc = QProcess(self)
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._done)
        self._err = []
        self.cancelled = False

    def start(self):
        exe = find_builder()
        if not exe:
            self.finished.emit(False, 'bin/fastfrac not found: run make, or set FASTFRAC_BIN', self.outdir)
            return
        env = QProcessEnvironment.systemEnvironment()
        env.insert('OMP_NUM_THREADS', str(self.threads))
        self.proc.setProcessEnvironment(env)
        self.proc.readyReadStandardError.connect(lambda: self._err.append(bytes(self.proc.readAllStandardError()).decode(errors='replace')))
        self.proc.start(exe, self.args + [f'--out={self.outdir}'])

    def cancel(self):
        self.cancelled = True
        self.proc.kill()

    def _read(self):
        for line in bytes(self.proc.readAllStandardOutput()).decode(errors='replace').splitlines():
            if line.startswith('PROGRESS '):
                head, _, text = line.partition(' | ')
                try:
                    a, b = head.split()[1:3]
                    self.progress.emit(int(a), int(b), text.strip())
                except ValueError:
                    pass
            elif line.startswith('STAGE '):
                self.stage.emit(line[6:].strip())

    def _done(self, code, status):
        if self.cancelled:
            self.finished.emit(False, 'cancelled', self.outdir)
        elif code == 0:
            self.finished.emit(True, 'done', self.outdir)
        else:
            self.finished.emit(False, (''.join(self._err).strip() or f'exit status {code}'), self.outdir)
