import datetime
import os


class MethodologyLog:
    """Represents a single methodology log entry."""

    def __init__(self, log):
        self.log = log


class MethodologyLogger:
    """Appends timestamped workflow steps to methodology.md."""

    def __init__(self, log_file='methodology.md'):
        self.log_file = log_file

    def log_methodology(self, methodology_log):
        """Append a methodology entry, creating the top-level header only once."""
        needs_header = (not os.path.exists(self.log_file)) or (os.path.getsize(self.log_file) == 0)
        timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        with open(self.log_file, 'a', encoding='utf-8') as f:
            if needs_header:
                f.write('# Methodology Log\n\n')
            f.write('## {0}\n'.format(timestamp))
            f.write('{0}\n\n'.format(methodology_log.log.rstrip()))
