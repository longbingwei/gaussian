"""Job-file parsing shared with the native CLI (fdv2 JobFile conventions).

Format: `key = value` lines; `#` starts a comment (trailing included);
blank lines are skipped; a physical line whose last token is `&` is
continued on the next line; lines without `=` and lines with an empty key
or value are skipped with a warning on stderr; the last occurrence of a
key wins; unknown keys are preserved. Command line: every token
containing `=` is a `key=value` override applied on top of the job; the
first token without `=` is the job file; with no job file the job is
read from stdin.
"""
import sys

from .physconst import DEFAULT_PHYS_CONST, phys_const_from_job


def _warn(message):
    print(message, file=sys.stderr)


class JobFile:
    def __init__(self):
        self._job = {}
        self._src = "<none>"

    @property
    def src_name(self):
        return self._src

    def all(self):
        return dict(self._job)

    def load_cli(self, tokens):
        """Apply `key=value` overrides and load the first bare token as job file.

        Returns False (message on stderr) if the job file cannot be opened.
        With no bare token the job is read from stdin.
        """
        overrides = {}
        job_path = None
        for token in tokens:
            if "=" in token:
                key, value = token.split("=", 1)
                overrides[key.strip()] = value.strip()
            elif job_path is None:
                job_path = token
            else:
                _warn(f"[JobFile] WARNING: multiple job files given ('{token}' "
                      "ignored)")
        if job_path is None:
            self.load_stdin()
        elif not self.load_file(job_path):
            return False
        self._job.update(overrides)
        return True

    def load_stream(self, stream, src_name):
        self._src = src_name
        lineno = 0
        first_line = 0
        logical = ""
        continuing = False
        for raw in stream:
            lineno += 1
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if not continuing:
                first_line = lineno
            if line.endswith("&") and (len(line) == 1 or line[-2].isspace()):
                continuing = True
                line = line[:-1].strip()
            else:
                continuing = False
            if logical and line:
                logical += " "
            logical += line
            if continuing:
                continue
            line, logical = logical, ""
            if "=" not in line:
                _warn(f"[JobFile] WARNING {src_name}:{first_line}: ignored line "
                      f"(no '='): '{line}'")
                continue
            key, value = line.split("=", 1)
            key, value = key.strip(), value.strip()
            if not key or not value:
                _warn(f"[JobFile] WARNING {src_name}:{first_line}: ignored "
                      f"incomplete line: '{line}'")
                continue
            self._job[key] = value
        if continuing:
            _warn(f"[JobFile] WARNING {src_name}:{first_line}: ignored unfinished "
                  f"continuation: '{logical}'")

    def load_file(self, path):
        try:
            stream = open(path, encoding="utf-8")
        except OSError:
            _warn(f"JobFile: cannot open job file '{path}'")
            return False
        with stream:
            self.load_stream(stream, str(path))
        return True

    def load_stdin(self):
        self.load_stream(sys.stdin, "<stdin>")

    def has(self, key):
        return key in self._job

    def get(self, key, default=""):
        return self._job.get(key, default)

    def flag(self, key, default):
        if key not in self._job:
            return default
        return self._job[key].lower() in ("on", "true", "yes")

    def get_double(self, key, default):
        return float(self._job[key]) if key in self._job else default

    def get_int(self, key, default):
        return int(self._job[key]) if key in self._job else default

    def set(self, key, value):
        self._job[key] = value


def parse_num_list(text):
    """Parse a whitespace-separated list of numbers; empty is an error."""
    words = text.split()
    values = [float(word) for word in words]
    if not values:
        raise ValueError(f"parseNumList: empty number list '{text}'")
    return values


__all__ = ["JobFile", "parse_num_list", "phys_const_from_job",
           "DEFAULT_PHYS_CONST"]
