#!/usr/bin/env python
"""Signatures of an API page, read from the public surface the SWIG target generated for that language.

Writes {"Class.name": [signature, ...]} (free functions under their bare name) for conf.py. One reader
per artifact; every overload the language exposes is listed, helper plumbing and internal classes are not.
Where the target's doc comments hold SWIG's prototypes (casadi's type names, as in Python's docstrings
and MATLAB's help), those are shown: the exact types are what the language's own tooling displays.
Usage: python signatures.py <lang> <artifact> <output.json>
  javascript  casadi.d.ts
  java        directory with org/casadi/*.java
  csharp      casadi.cs
  matlab      directory with +casadi/*.m (help-text prototypes)
  julia       casadi.jl (method definitions)
"""
import glob
import json
import os
import re
import sys
from html import unescape

FREE = ('ca',)  # classes holding the free functions
INTERNAL_CLASS = re.compile(r'^(SWIGTYPE_|Swig)|JNI$|Constants$')


def _add(out, cls, name, sig):
    key = name if cls is None or cls in FREE else cls + '.' + name
    sigs = out.setdefault(key, [])
    if sig not in sigs:
        sigs.append(sig)


def _protos(doc, name):
    """The prototypes of name in a doc comment: lines 'name(...)' or 'name(...) -> T'."""
    proto = re.compile(r'^\s*(%s\(.*\)(?: -> .*)?)\s*$' % re.escape(name))
    return [m.group(1) for m in (proto.match(unescape(l)) for l in doc) if m]


def _add_doc(out, cls, name, doc, sig):
    for s in _protos(doc, name) or [sig]:
        _add(out, cls, name, s)


def _args(text):
    """Split a parameter list at top-level commas."""
    out, depth, cur = [], 0, ''
    for ch in text:
        depth += ch in '(<[{'
        depth -= ch in ')>]}'
        if ch == ',' and depth == 0:
            out.append(cur.strip())
            cur = ''
        else:
            cur += ch
    return [a for a in out + [cur.strip()] if a]


def _ts_type(t):
    """A TypeScript type in the prototype vocabulary of the other pages: dict:T, [T], int."""
    t = t.strip()
    alts = _split_top(t, '|')
    if len(alts) > 1:
        return ' | '.join(_ts_type(a) for a in alts)
    if t.endswith('[]'):
        return '[' + _ts_type(t[:-2]) + ']'
    m = re.match(r'^Record<string,\s*(.*)>$', t)
    if m:
        v = _ts_type(m.group(1))
        return 'dict' if v in ('GenericType', 'any') else 'dict:' + v
    if t.startswith('[') and t.endswith(']'):
        return '(' + ', '.join(_ts_type(x) for x in _args(t[1:-1])) + ')'
    return {'int64': 'int', 'GenericType': 'any'}.get(t, t)


def _split_top(text, sep):
    out, depth, cur = [], 0, ''
    for ch in text:
        depth += ch in '(<[{'
        depth -= ch in ')>]}'
        if ch == sep and depth == 0:
            out.append(cur)
            cur = ''
        else:
            cur += ch
    return [a for a in out + [cur] if a.strip()]


def _ts_proto(name, args, ret):
    """name(T a, T b) -> R from a TypeScript parameter list and result type"""
    ps = []
    for a in _args(args[1:-1]):
        m = re.match(r'^(\.\.\.)?(\w+)(\?)?:\s*(.*)$', a)
        if not m:
            ps.append(a)
            continue
        rest, pname, opt, typ = m.groups()
        ps.append('%s%s %s%s' % ('...' if rest else '', _ts_type(typ), pname, '?' if opt else ''))
    r = _ts_type(ret) if ret and ret != 'void' else ''
    return '%s(%s)%s' % (name, ', '.join(ps), ' -> ' + r if r else '')


def javascript(src):
    """casadi.d.ts: class members and exported functions; input aliases _T (T or convertible) print as T,
    types in the casadi vocabulary of the other pages (dict:SX, [DM])."""
    cls_re = re.compile(r'^export declare class (\w+?)(?:__class)?\b')
    member = re.compile(r'^  (?:static )?(\w+)(\(.*\))(?::\s*(.*?))?;$')
    function = re.compile(r'^export function (\w+)(\(.*\)):\s*(.*?);$')
    alias = re.compile(r'\b_(\w)')
    out, cls = {}, None
    for line in open(src):
        line = line.rstrip('\n')
        m = cls_re.match(line)
        if m:
            cls = m.group(1)
            continue
        if line == '}':
            cls = None
            continue
        m = function.match(line) if cls is None else member.match(line)
        if not m:
            continue
        name, args, ret = m.group(1), alias.sub(r'\1', m.group(2)), alias.sub(r'\1', m.group(3) or '')
        if name == 'constructor':
            _add(out, cls, cls, _ts_proto(cls, args, ''))
        else:
            _add(out, cls, name, _ts_proto(name, args, ret))
    return out


def java(src):
    """org/casadi/*.java: public methods and constructors of the proxy classes (ca holds the free functions)."""
    out = {}
    method = re.compile(r'^  public (?:static )?(?:final )?(?:synchronized )?([\w.<>,?\[\] ]+?) (\w+)\((.*?)\)(?: throws [\w., ]+)? \{')
    plumbing = re.compile(r'^(swig|getCPtr$|delete$|finalize$)|_GetInterfaceCPtr$')
    for path in sorted(glob.glob(os.path.join(src, 'org', 'casadi', '*.java'))):
        cls = os.path.basename(path)[:-5]
        if INTERNAL_CLASS.search(cls):
            continue
        doc = []
        for line in open(path):
            if re.match(r'^  /\*\*', line):
                doc = []
            if re.match(r'^   ?\*', line):
                doc.append(re.sub(r'^   ?\*', '', line.rstrip('\n')))
                continue
            m = re.match(r'^  public %s\((.*?)\) \{' % cls, line)
            if m:
                _add_doc(out, cls, cls, doc, '%s(%s)' % (cls, m.group(1)))
                doc = []
                continue
            m = method.match(line)
            if m and not plumbing.search(m.group(2)):
                ret, name, args = m.groups()
                _add_doc(out, cls, name, doc, '%s %s(%s)' % (ret, name, args))
            if line.strip() and not line.lstrip().startswith('@'):
                doc = []
    return {k: [s.replace('java.util.', '') for s in v] for k, v in out.items()}


def csharp(src):
    """casadi.cs: public methods and constructors of the proxy classes (ca holds the free functions)."""
    out, cls = {}, None
    cls_re = re.compile(r'^public (?:abstract |static |sealed )*(?:partial )?class (\w+)')
    method = re.compile(r'^  public (?:static |override |virtual |new |unsafe )*([\w.<>,()\[\] ]+?) (\w+)\((.*?)\) \{')
    doc = []
    for line in open(src):
        if line.lstrip().startswith('///'):
            doc.append(line.lstrip()[3:].rstrip('\n'))
            continue
        m = cls_re.match(line)
        if m:
            cls, doc = m.group(1), []
            continue
        if cls is None or INTERNAL_CLASS.search(cls):
            doc = []
            continue
        m = re.match(r'^  public %s\((.*?)\)(?: : (?:base|this)\(.*\))? \{' % cls, line)
        if m:
            _add_doc(out, cls, cls, doc, '%s(%s)' % (cls, m.group(1)))
            doc = []
            continue
        m = method.match(line)
        if m and not m.group(2).lower().startswith('swig') and m.group(2) != 'Dispose':
            ret, name, args = m.groups()
            _add_doc(out, cls, name, doc, '%s %s(%s)' % (ret, name, args))
        if line.strip() and not line.lstrip().startswith('['):
            doc = []
    strip = lambda s: s.replace('System.Collections.Generic.', '').replace('System.', '')
    return {k: [strip(s) for s in v] for k, v in out.items()}


def matlab(src):
    """+casadi/*.m: the prototypes in the help text of each method (NAME in capitals, as MATLAB help has it)."""
    out = {}
    for path in sorted(glob.glob(os.path.join(src, '+casadi', '*.m'))):
        cls = os.path.basename(path)[:-2]
        if INTERNAL_CLASS.search(cls):
            continue
        text = open(path, errors='replace').read()
        if not re.search(r'^\s*classdef ', text, re.M):
            cls = None  # a function file: a free function of the package
        name = None
        for line in text.split('\n'):
            m = re.match(r'^\s*function (?:\w+|\[[\w, ]*\]) = (\w+)\(', line)
            if m:
                name = m.group(1)
                continue
            if name is None:
                continue
            m = re.match(r'^\s*%\s{2,}((?:\S.*= )?' + re.escape(name.upper()) + r'\(.*\))\s*$', line)
            if m:
                _add(out, cls, name, m.group(1))
            elif not line.lstrip().startswith('%'):
                name = None if line.strip().startswith('end') else name
    # the overload-group sections of the help repeat prototypes without their outputs
    return {k: [s for s in v if not any(o.endswith('= ' + s) for o in v)] for k, v in out.items()}


def julia(src):
    """casadi.jl: the method definitions; a method's class is the type of its self argument."""
    out = {}
    head = re.compile(r'^([A-Za-z_]\w*!?)\((.*?)\)(?:::\S+)? = (.*)$')
    text = open(src).read()
    # @doc """ ... """ name: the prototypes of name, the methods' self typed by their class
    docs = {}
    for m in re.finditer(r'^@doc """\n(.*?)\n""" (\w+!?)$', text, re.M | re.S):
        docs.setdefault(m.group(2), []).extend(m.group(1).split('\n'))
    seen = set()
    for line in text.split('\n'):
        m = head.match(line)
        if not m or m.group(1).startswith('_'):
            continue
        name, args, body = m.groups()
        if '_swig_' not in body:
            continue
        parts = _args(args)
        cls = None
        if parts and parts[0].startswith('self::'):
            cls = parts[0][6:]
        r = re.match(r'(?:GC\.@preserve \w+ begin )?(\w+)\(_check\(', body)
        ret = r.group(1) if r else ('Tuple' if body.rstrip().endswith('::Tuple') else None)
        sig = '%s(%s)%s' % (name, args, ' -> ' + ret if ret else '')
        protos = _protos(docs.get(name, []), name)
        if not protos:
            _add(out, cls, name, sig)
        elif (cls, name) not in seen:
            seen.add((cls, name))
            # a class's methods: the prototypes taking self; free functions: the others
            for s in protos:
                if (cls is not None) == bool(re.match(r'%s\(self\b' % re.escape(name), s)):
                    _add(out, cls, name, s)
    return out


if __name__ == '__main__':
    lang, src, dest = sys.argv[1:4]
    data = globals()[lang](src)
    json.dump(data, open(dest, 'w'), indent=0)
    print('signatures %s: %d entries' % (lang, len(data)))
