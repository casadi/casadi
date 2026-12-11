#!/usr/bin/env python
"""Read a header with its \\snippetdoc example blocks put in place, as Doxygen shows them.

A doc comment may hold a line "\\snippetdoc foo.dox xyz" where its \\lang groups were; foo.dox, next
to the header, holds them between two marker lines "//! [xyz]". Doxygen inserts the block itself
(EXAMPLE_PATH); doctest_headers.parse reads headers through lines() so the doctests and the API
pages see the same comments. lang_externalize.py moves groups out.
"""
import os
import re

SNIPPET = re.compile(r"\\snippetdoc (\S+) (\S+)$")
MARKER = re.compile(r"^//! \[(\S+)\]\s*$")


def blocks(path):
    """{block id: [(lineno, line)]} of a .dox file"""
    out, cur = {}, None
    with open(path) as f:
        for i, line in enumerate(f.read().split("\n"), 1):
            m = MARKER.match(line)
            if m and cur is None:
                cur = out.setdefault(m.group(1), [])
            elif m:
                cur = None
            elif cur is not None:
                cur.append((i, line))
    return out


def lines(path):
    """(file, lineno, line) of a header, each \\snippetdoc line replaced by its block, with the line
    prefix of the \\snippetdoc line"""
    cache = {}
    with open(path) as f:
        text = f.read().split("\n")
    for i, line in enumerate(text, 1):
        m = SNIPPET.search(line)
        if not m:
            yield path, i, line
            continue
        dox = os.path.join(os.path.dirname(path), m.group(1))
        if dox not in cache:
            cache[dox] = blocks(dox)
        if m.group(2) not in cache[dox]:
            raise ValueError("%s:%d: no block [%s] in %s" % (path, i, m.group(2), dox))
        prefix = line[:m.start()]
        for j, l in cache[dox][m.group(2)]:
            yield dox, j, (prefix + l) if l else prefix.rstrip()
