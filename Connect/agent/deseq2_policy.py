"""Agent DESeq2 engine preference, isolated per request and thread."""

from contextlib import contextmanager
from contextvars import ContextVar
import re

DEFAULT_DESEQ2_ENGINE = 'pydeseq2'
_ENGINE = ContextVar('agent_deseq2_engine', default=DEFAULT_DESEQ2_ENGINE)


def explicit_deseq2_engine(text):
    text = str(text or '').lower()
    matches = []
    pattern = r'(?<![a-z0-9_])(?:pydeseq2|py_deseq2|deseq2_python|deseq2_r|r_deseq2)(?![a-z0-9_])|(?<![a-z0-9_])r\s*(?:包(?:的)?|版|package)?\s*deseq2(?![a-z0-9_])'
    for match in re.finditer(pattern, text):
        prefix = text[max(0, match.start() - 30):match.start()]
        if re.search(r"(?:不要(?:使用|用)?|不用|不使用|不选|无需|\bnot|\bwithout|\bdon't use|\bdo not use)\s*$", prefix):
            continue
        matches.append('pydeseq2' if match.group() in ('pydeseq2', 'py_deseq2', 'deseq2_python') else 'r')
    return matches[-1] if matches else None


def current_deseq2_engine():
    return _ENGINE.get()


def requested_deseq2_engine(question='', user_request=''):
    return (explicit_deseq2_engine(user_request)
            or explicit_deseq2_engine(question) or DEFAULT_DESEQ2_ENGINE)


def resolve_deseq2_method(method=None):
    """Bare DESeq2 follows the request preference, defaulting to Python."""
    value = str(method or '').strip().lower().replace('-', '_')
    if value in ('pydeseq2', 'py_deseq2', 'deseq2_python'):
        return 'pydeseq2'
    if value in ('deseq2_r', 'r_deseq2'):
        return 'deseq2_r'
    if value == 'deseq2':
        return 'deseq2_r' if current_deseq2_engine() == 'r' else 'pydeseq2'
    return value


@contextmanager
def deseq2_request(question='', user_request=''):
    engine = requested_deseq2_engine(question, user_request)
    token = _ENGINE.set(engine)
    try:
        yield engine
    finally:
        _ENGINE.reset(token)
