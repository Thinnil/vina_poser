import datetime

class MethodologyLog:
    def __init__(self, log):
        self.log = log

class MethodologyLogger:
    def log_methodology(self, methodology_log):
        with open('methodology.md', 'a') as f:
            f.write(f'# Methodology Log\n')
            f.write(f'## {datetime.datetime.now()}\n')
            f.write(f'{methodology_log.log}\n')