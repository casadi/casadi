#!/usr/bin/env python
"""Move the \\lang groups of doc comments to the .dox next to the header, as \\snippetdoc blocks.

Each run of consecutive groups (blank lines between them only) in a comment ending in
\\identifier{xyz} becomes block L_xyz (L_xyz_2, ... for later runs) of foo.dox, and the header keeps the
line "\\snippetdoc foo.dox L_xyz" in its place, with the line prefix of the run's \\lang lines. A comment
moves only when lang_snippets.lines gives it back byte for byte; others keep their groups inline. New
blocks go after those already in foo.dox.
Usage: python lang_externalize.py <header> ...
"""
import os
import re
import sys

from lang_snippets import blocks


def bare(t):
    return re.sub(r"^\s*\*?\s?", "", t).strip()


IDENTIFIER = re.compile(r"\\identifier\{(\w+)\}")


def split(comment, dox_name):
    """(comment with \\snippetdoc lines, {block id: lines}), or None"""
    ids = [m.group(1) for m in (IDENTIFIER.search(l) for l in comment) if m]
    if not ids:
        return None
    keep, out, k = [], {}, 0
    while k < len(comment):
        m = re.match(r"\\lang\{\w+\}$", bare(comment[k]))
        if not m:
            keep.append(comment[k])
            k += 1
            continue
        prefix = comment[k][:comment[k].index("\\lang")]
        # after a shallower text line, Doxygen's Markdown reads the inserted lines as a code block
        before = [l for l in keep[1:] if l.strip() and not l.lstrip().startswith("*")]
        if before and len(before[-1]) - len(before[-1].lstrip()) < len(prefix) - len(prefix.lstrip()):
            return None
        # the run: groups with only blank lines between them
        e, last = k, k
        while e < len(comment):
            if re.match(r"\\lang\{\w+\}$", bare(comment[e])):
                while bare(comment[e]) != "\\endlang":
                    e += 1
                last = e
                e += 1
            elif bare(comment[e]) == "" and "*/" not in comment[e]:
                e += 1
            else:
                break
        run = comment[k:last + 1]
        body = []
        for l in run:
            if l.startswith(prefix):
                body.append(l[len(prefix):])
            elif l.rstrip() == prefix.rstrip() or not l.strip():
                body.append("")
            else:
                return None
        bid = "L_" + ids[-1] + ("" if not out else "_%d" % (len(out) + 1))
        out[bid] = body
        keep.append("%s\\snippetdoc %s %s" % (prefix, dox_name, bid))
        k = last + 1
    return (keep, out) if out else None


def externalize(path):
    """Number of comments moved and the first lines of those kept inline"""
    dox = os.path.splitext(path)[0] + ".dox"
    dox_lines = []
    if os.path.exists(dox):
        with open(dox) as f:
            dox_lines = f.read().rstrip("\n").split("\n") + [""]
    with open(path) as f:
        text = f.read().split("\n")
    out, moved, skipped, i = [], 0, [], 0
    while i < len(text):
        if "/**" not in text[i] and "/*!" not in text[i]:
            out.append(text[i])
            i += 1
            continue
        j = i
        while "*/" not in text[j]:
            j += 1
        comment = text[i:j + 1]
        s = split(comment, os.path.basename(dox))
        if s:
            keep, bl = s
            back = []
            for l in keep:
                m = re.search(r"\\snippetdoc \S+ (\S+)$", l)
                if m and m.group(1) in bl:
                    prefix = l[:m.start()]
                    back += [(prefix + b) if b else prefix.rstrip() for b in bl[m.group(1)]]
                else:
                    back.append(l)
            if back == comment:
                for bid, body in bl.items():
                    dox_lines += ["//! [%s]" % bid] + body + ["//! [%s]" % bid, ""]
                comment = keep
                moved += 1
            else:
                skipped.append(i + 1)
        out += comment
        i = j + 1
    if moved:
        with open(dox, "w") as f:
            f.write("\n".join(dox_lines))
        with open(path, "w") as f:
            f.write("\n".join(out))
        # Doxygen finds a block by the text [id]: it must occur on its two marker lines only
        whole = "\n".join(dox_lines)
        dup = [bid for bid in blocks(dox) if whole.count("[%s]" % bid) != 2]
        if dup:
            raise ValueError("%s: block ids also occur in the text: %s" % (dox, ", ".join(dup)))
    return moved, skipped


if __name__ == "__main__":
    for p in sys.argv[1:]:
        moved, skipped = externalize(p)
        print("%s: %d comments moved%s" % (p, moved, "; kept inline: line " + ", ".join(
            str(k) for k in skipped) if skipped else ""))
