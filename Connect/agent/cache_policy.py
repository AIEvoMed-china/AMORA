"""Request-scoped cache controls for GUI, CLI and local scientific engines.

Context variables isolate simultaneous requests. No global environment changes,
cache deletion, or changes to the chosen scientific method are needed.
"""
from __future__ import annotations

from collections import Counter
from contextlib import contextmanager
from contextvars import ContextVar
from functools import wraps
import inspect
import re
import sys

# Both import paths occur in the GUI/headless bridge. They must share one scope.
sys.modules.setdefault('Connect.agent.cache_policy', sys.modules[__name__])
sys.modules.setdefault('agent.cache_policy', sys.modules[__name__])

_POLICY = ContextVar('amora_cache_policy', default=None)
_AUDIT = ContextVar('amora_cache_audit', default=None)


def _bool(value, name):
    if isinstance(value, bool):
        return value
    if value in (0, 1):
        return bool(value)
    if isinstance(value, str) and value.strip().casefold() in ('true', 'false', '1', '0', 'yes', 'no', 'on', 'off'):
        return value.strip().casefold() in ('true', '1', 'yes', 'on')
    raise ValueError(f'{name} must be true or false.')


def cache_request_flags(text=''):
    """Parse only cache controls, not general 'continue' or scientific choices."""
    text = str(text or '')
    flags = {}
    for key in ('force_recompute', 'use_cache'):
        hit = re.search(rf'\b{key}\s*[:=]\s*(true|false|1|0|yes|no|on|off)\b', text, re.I)
        if hit:
            flags[key] = _bool(hit[1], key)
    if re.search(r'(?:禁用|关闭|不使用|不要使用|不用|不再使用)\s*(?:任何|所有|已有|旧)?\s*缓存|'
                 r'\b(?:disable|without\s+using|do\s+not\s+use)\s+(?:the\s+|any\s+)?cach(?:e|ing)\b', text, re.I):
        flags['use_cache'] = False
    if re.search(r'(?:不要|不再|禁止|不|别)\s*(?:读取|读|复用|沿用)\s*(?:任何|所有|已有|旧|历史|之前的)?\s*缓存|'
                 r'(?:跳过|绕过|忽略)\s*(?:所有|已有|旧|历史)?\s*缓存|'
                 r'强制\s*(?:重新计算|重新分析|重新运行|重算|重跑)|(?:全部|从头)\s*(?:重算|重新计算|计算)|'
                 r'\b(?:force[_ -]*(?:recompute|refresh)(?!\s*[:=])|recompute\s+from\s+scratch|'
                 r'(?:do\s+not|without)\s+read(?:ing)?\s+(?:the\s+|any\s+)?cache|'
                 r'(?:skip|bypass|ignore)\s+(?:the\s+|any\s+)?cache)\b', text, re.I):
        flags['force_recompute'] = True
    return flags


def current_cache_policy():
    return dict(_POLICY.get() or {'mode': 'auto', 'read_cache': True, 'write_cache': True,
                                 'source': 'default', 'force_recompute': False, 'use_cache': True})


def cache_policy_record():
    record = current_cache_policy()
    record['events'] = dict(_AUDIT.get() or {})
    record['original_caches_deleted'] = False
    return record


def note_cache_event(layer, event):
    audit = _AUDIT.get()
    if audit is not None:
        audit[f'{layer}:{event}'] += 1


def cache_reads_allowed(layer='cache'):
    allowed = current_cache_policy()['read_cache']
    if not allowed:
        note_cache_event(layer, 'read_bypassed')
    return allowed


def cache_writes_allowed(layer='cache'):
    allowed = current_cache_policy()['write_cache']
    if not allowed:
        note_cache_event(layer, 'write_bypassed')
    return allowed


@contextmanager
def cache_scope(params=None, text=''):
    params = params or {}
    policy = current_cache_policy()
    textual = cache_request_flags(text)
    sources = [] if policy['source'] == 'default' else policy['source'].split('+')
    # A child/model step cannot weaken the human request's inherited policy.
    for source, flags in [('explicit_parameters', params), ('user_text', textual)]:
        if 'use_cache' in flags and flags['use_cache'] is not None and not _bool(flags['use_cache'], 'use_cache'):
            policy.update(mode='off', read_cache=False, write_cache=False, use_cache=False, force_recompute=True)
            sources.append(source)
        if 'force_recompute' in flags and flags['force_recompute'] is not None and _bool(flags['force_recompute'], 'force_recompute'):
            policy.update(read_cache=False, force_recompute=True)
            if policy['mode'] != 'off':
                policy.update(mode='refresh', write_cache=True)
            sources.append(source)
    if sources:
        policy['source'] = '+'.join(dict.fromkeys(sources))
    token = _POLICY.set(policy)
    audit_token = _AUDIT.set(Counter()) if _AUDIT.get() is None else None
    try:
        yield policy
    finally:
        _POLICY.reset(token)
        if audit_token is not None:
            _AUDIT.reset(audit_token)


def cache_controlled(function):
    """Public pure-Python entry points honor parameters and natural wording."""
    signature = inspect.signature(function)
    @wraps(function)
    def invoke(*args, **kwargs):
        bound = signature.bind_partial(*args, **kwargs)
        with cache_scope(bound.arguments, bound.arguments.get('user_request', '')):
            with cache_scope(bound.arguments.get('plan') or {}):
                with cache_scope(bound.arguments.get('runtime_params') or {}):
                    result = function(*args, **kwargs)
                    if isinstance(result, dict):
                        result['cache_policy'] = cache_policy_record()
                    return result
    return invoke
