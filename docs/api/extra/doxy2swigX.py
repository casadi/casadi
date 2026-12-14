#
#     This file is part of CasADi.
#
#     CasADi -- A symbolic framework for dynamic optimization.
#     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
#                             KU Leuven. All rights reserved.
#     Copyright (C) 2011-2014 Greg Horn
#
#     CasADi is free software; you can redistribute it and/or
#     modify it under the terms of the GNU Lesser General Public
#     License as published by the Free Software Foundation; either
#     version 3 of the License, or (at your option) any later version.
#
#     CasADi is distributed in the hope that it will be useful,
#     but WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#     Lesser General Public License for more details.
#
#     You should have received a copy of the GNU Lesser General Public
#     License along with CasADi; if not, write to the Free Software
#     Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
#
#
from doxy2swig import *

import sys

import ipdb
import texttable
import re

import lxml.etree as ET
import pydot
import os
cwd = os.getcwd()

import pathlib
stem = str(pathlib.Path(cwd).parent.parent.parent)

expression_tools = set()

compound_docs = {}  # compound id -> parsed xml
compound_refids = {}  # class name -> compound id


renamed_tools = {}  # C++ friend name -> casadi_<swig name>, from %rename(friend) casadi_x;
for r in open("../../../swig/casadi.i","r"):
  if "casadi_" in r:
    for m in re.finditer(r"\bcasadi_(\w+)\s*\(", r):
      expression_tools.add(m.group(1))
    m = re.match(r"\s*%rename\((\w+)\)\s+casadi_(\w+)\s*;", r)
    if m and not m.group(1).startswith("_"):
      renamed_tools[m.group(1)] = m.group(2)
# DECL wrappers that call a friend of another name, e.g. casadi_power -> pow
for r in open("../../../swig/casadi.i","r"):
  m = re.search(r"\bcasadi_(\w+)\([^)]*\)\s*\{\s*(?:using [\w:]+;\s*)?return (\w+)\(", r)
  if m and m.group(2) not in expression_tools:
    renamed_tools.setdefault(m.group(2), m.group(1))

# Classes whose friends/statics back the module-level casadi_<name> wrappers
tool_classes = ("GenericMatrixCommon", "GenericExpressionCommon", "SparsityInterfaceCommon",
                "MatrixCommon", "MX", "Matrix<")

aliases = {}
for line in open('../Doxyfile.in','r'):
  if line.startswith('ALIASES'):
    m = re.search('\+=\s*(\w+)\s*=\s*"(.*?)"',line) 
    if m:
      aliases[m.group(1)]=m.group(2)

print(aliases)


def astext(node,whitespace=False,escape=True,strictspacing=False):
  r = []
  if node.nodeType == node.TEXT_NODE:
    d = node.data
    if escape:
      d = d.replace('\\', r'\\\\')
      d = d.replace('"', r'\"')
    if not(whitespace or strictspacing):
      d = d.strip()
    r.append(d)
  elif hasattr(node,'tagName') and node.tagName=="sp":
    return " "
  elif hasattr(node,'tagName') and node.tagName=="htmlonly":
    return ""
  elif hasattr(node,'tagName') and node.tagName=="computeroutput" and not strictspacing:
    return "``%s``" % "".join(astext(c,whitespace=whitespace,escape=escape,strictspacing=True) for c in node.childNodes).strip()
  elif hasattr(node,'childNodes'):
    for node in node.childNodes:
      r.append(astext(node,whitespace=whitespace,escape=escape,strictspacing=strictspacing))
  if strictspacing:
    return ("".join(r))
  else:
    return tidy_spacing(" ".join(r))


def tidy_spacing(t):
  """Undo the blanks that joining child nodes puts before punctuation and inside brackets."""
  t = re.sub(r"\s+([,.;:!?)\]])", r"\1", t)
  return re.sub(r"([(\[])\s+", r"\1", t).strip()


def scope_class(node):
  """casadi::GenericMatrix for a memberdef with definition 'casadi_int casadi::GenericMatrix< MatType >::nnz'"""
  d = node.getElementsByTagName("definition")
  name = node.getElementsByTagName("name")[0].firstChild.data
  if not d or not d[0].firstChild or "::" + name not in d[0].firstChild.data: return None
  s = d[0].firstChild.data
  s = s[:s.rindex("::" + name)].rstrip()
  if s.endswith(">"):
    depth = 0
    for i in range(len(s) - 1, -1, -1):
      depth += {">": 1, "<": -1}.get(s[i], 0)
      if depth == 0:
        s = s[:i].rstrip()
        break
  return s.split()[-1] if s.split() else None


def with_defvals(node, args):
  """Put the <param><defval>s back into an argsstring taken from a definition without them (doxygen >= 1.9.2)."""
  defvals = [p.getElementsByTagName("defval") for p in node.childNodes if p.nodeName == "param"]
  if "=" in args or not any(defvals) or not args.startswith("("): return args
  pieces, depth, start = [], 0, 1
  for i, c in enumerate(args):
    if c in "(<[": depth += 1
    if c in ")>]": depth -= 1
    if (c == "," and depth == 1) or depth == 0:
      pieces.append(args[start:i])
      start = i + 1
      if depth == 0: break
  if len(pieces) != len(defvals): return args
  for k, d in enumerate(defvals):
    if d: pieces[k] += "=" + astext(d[0], escape=False)
  return "(" + ",".join(pieces) + args[start-1:]


_lines_cache = {}
def file_lines(path):
  if path not in _lines_cache:
    try:
      with open(path) as f:
        _lines_cache[path] = f.read().split("\n")
    except IOError:
      _lines_cache[path] = []
  return _lines_cache[path]

def snippet_sources(header, line):
  """(.dox path, line) of the \\snippetdoc blocks in the doc comment above a declaration"""
  text = file_lines(header)
  i = line - 2
  if i >= len(text):
    return []
  while i >= 0 and line - 2 - i < 3 and "*/" not in text[i]:
    i -= 1
  if i < 0 or "*/" not in text[i]:
    return []
  j = i
  while j >= 0 and "/**" not in text[j] and "/*!" not in text[j]:
    j -= 1
  out = []
  for l in text[max(j, 0):i + 1]:
    m = re.search(r"\\snippetdoc (\S+) (\S+)$", l)
    if m:
      dox = os.path.join(os.path.dirname(header), m.group(1))
      marker = "//! [%s]" % m.group(2)
      k = [n for n, d in enumerate(file_lines(dox), 1) if d.strip() == marker]
      # blocks without \lang groups (e.g. \since) hold no examples
      if len(k) > 1 and any("\\lang{" in d for d in file_lines(dox)[k[0]:k[1] - 1]):
        out.append((dox, k[0] + 1))
  return out

def tidy_lang(text):
  """One blank line before each <lang:x> or </lang> line, none after it."""
  out = []
  for l in text.split("\n"):
    if re.match(r"(<lang:\w+>|</lang>)$", l):
      while out and out[-1] == "":
        out.pop()
      if out and not re.match(r"(<lang:\w+>|</lang>)$", out[-1]):
        out.append("")
    elif l == "" and out and re.match(r"(<lang:\w+>|</lang>)$", out[-1]):
      continue
    out.append(l)
  return "\n".join(out)


class Doxy2SWIG_X(Doxy2SWIG):

  def __init__(self, *args, **kwargs):
    self.internal = kwargs["internal"]
    del kwargs["internal"]
    self.deprecated = kwargs["deprecated"]
    del kwargs["deprecated"]
    self.merge = kwargs["merge"]
    del kwargs["merge"]
    self.groupdoc = kwargs["groupdoc"]
    del kwargs["groupdoc"]
    Doxy2SWIG.__init__(self,*args, **kwargs)
    # casadi_<name> wrappers already documented: the first (primary) overload wins
    self.routed = set()

    # doxygen >= 1.9.2 writes a grouped member only in its group, its class/namespace gets a <member refid>
    for m in self.xmldoc.getElementsByTagName("member"):
      if m.parentNode.tagName == "sectiondef":
        m.parentNode.replaceChild(self.xmldoc.ownerDocument.importNode(self.memberdef(m.attributes['refid'].value), True), m)

    # doxygen >= 1.9.2 gives a member pulled in with 'using' the id and doc of the using line: restore 1.9.1's base member
    for c in self.xmldoc.getElementsByTagName("compounddef"):
      cid = c.attributes['id'].value
      cname = c.getElementsByTagName("compoundname")[0].firstChild.data
      bases = [e.attributes['refid'].value for e in c.getElementsByTagName("basecompoundref") if e.hasAttribute('refid')]
      for m in c.getElementsByTagName("memberdef"):
        if not m.attributes['id'].value.startswith(cid + "_1"): continue
        scope = scope_class(m)
        if scope is None and m.attributes['kind'].value == "friend":
          if any(self.base_friend(e, m) for e in bases): m.parentNode.removeChild(m)  # 1.9.1 did not list it
          continue
        if scope is None or scope == cname or scope not in self.compound_refids(): continue
        b = self.base_memberdef(self.compound_refids()[scope], m)
        if b:
          m.parentNode.replaceChild(self.xmldoc.ownerDocument.importNode(b, True), m)
        else:
          m.parentNode.removeChild(m)  # 1.9.1 did not list it

    # skip sharedobjectnode stuff
    for e in self.xmldoc.getElementsByTagName("compounddef"):
      for e2 in e.getElementsByTagName("inheritancegraph"):
        for e3 in e2.getElementsByTagName("node"):
          for e4 in e3.getElementsByTagName("label"):
            if "Node" in e4.firstChild.data:
              print("skipped")
              try:
                self.xmldoc.removeChild(e)
              except:
                pass

    self.docstringmap = {}
    self.active_docstring = None
    self.lang = None  # open \lang group
    self.add_text_counter = 0
    self.src = args[0]
    del self.ignores[self.ignores.index("programlisting")]

  def xml_path(self, name):
    cid = self.xmldoc.getElementsByTagName("compounddef")[0].attributes['id'].value
    return os.path.join(self.my_dir, os.path.relpath(name, os.path.dirname(cid) or ".") + ".xml")

  def memberdefs(self, compound):
    """The memberdefs of a compound, including its grouped ones"""
    if compound not in compound_docs:
      doc = minidom.parse(self.xml_path(compound))
      compound_docs[compound] = list(doc.getElementsByTagName("memberdef"))
      compound_docs[compound] += [self.memberdef(m.attributes['refid'].value) for m in doc.getElementsByTagName("member") if m.parentNode.tagName == "sectiondef"]
    return compound_docs[compound]

  def memberdef(self, refid):
    for e in self.memberdefs(refid[:refid.rindex("_1")]):
      if e.attributes['id'].value == refid: return e

  def base_memberdef(self, compound, m):
    """The memberdef of compound that m was pulled in from: same id hash, else same name and arguments"""
    b = self.memberdef(compound + m.attributes['id'].value[m.attributes['id'].value.rindex("_1"):])
    if b: return b
    sig = lambda e: [astext(e.getElementsByTagName(t)[0], escape=False) for t in ("name", "argsstring")]
    match = [e for e in self.memberdefs(compound) if sig(e) == sig(m)]
    if len(match) == 1: return match[0]

  def base_friend(self, compound, m):
    body = lambda e: [e.getElementsByTagName("location")[0].getAttribute(a) for a in ("bodyfile", "bodystart")]
    if not body(m)[0]: return None
    match = [e for e in self.memberdefs(compound) if e.attributes['kind'].value == "friend" and body(e) == body(m)]
    if len(match) == 1: return match[0]

  def compound_refids(self):
    if not compound_refids:
      for c in minidom.parse(self.xml_path("index")).getElementsByTagName("compound"):
        if c.attributes['kind'].value in ('class', 'struct'):
          compound_refids[c.getElementsByTagName("name")[0].firstChild.data] = c.attributes['refid'].value
    return compound_refids


  def generic_parse(self, node, pad=0):
        """A Generic parser for arbitrary tags in a node.

        Parameters:

         - node:  A node in the DOM.
         - pad: `int` (default: 0)

           If 0 the node data is not padded with newlines.  If 1 it
           appends a newline after parsing the childNodes.  If 2 it
           pads before and after the nodes are processed.  Defaults to
           0.

        """
        npiece = 0
        if pad:
            npiece = self.add_text_counter
            if pad == 2:
                self.add_text('\n')                
        for n in node.childNodes:
            self.parse(n)
        if pad:
            if self.add_text_counter > npiece:
                self.add_text('\n')
                
  def clean_pieces(self, pieces):
      """Cleans the list of strings given as `pieces`.  It replaces
      multiple newlines by a maximum of 2 and returns a new list.
      It also wraps the paragraphs nicely.
      
      """
      ret = []
      count = 0
      for i in pieces:
          if i == '\n':
              count = count + 1
          else:
              if i == '";':
                  if count:
                      ret.append('\n')
              elif count > 2:
                  ret.append('\n\n')
              elif count:
                  ret.append('\n'*count)
              count = 0
              ret.append(i)

      _data = "".join(ret)
      ret = []
      for i in _data.split('\n\n'):
          if i == 'Parameters:' or i == 'Exceptions:':
              ret.extend([i, '\n-----------', '\n\n'])
          elif i.find('// File:') > -1: # leave comments alone.
              ret.extend([i, '\n'])
          else:
              if i.strip().startswith(">") or "---" in i or "===" in i or "%%newline%%" in i:
                if "%%newline%%" in i:
                  _tmp = i.replace("%%newline%%","\n")
                else:
                  _tmp = i.strip()
              else:
                lines = i.strip().split("\n")
                if not any(l.lstrip().startswith(("* ", "- ")) for l in lines):
                  i = " ".join(l.strip() for l in lines)  # re-flow: header line breaks otherwise leak as block quotes
                _tmp = textwrap.fill(i.strip(), 80-4, break_long_words=False,drop_whitespace=True,replace_whitespace=False)
              _tmp = self.lead_spc.sub(r'\1"\2', _tmp)
              ret.extend([_tmp, '\n\n'])
      return ret
        
  def write(self, fname):
        o = my_open_write(fname)
        pieces = self.pieces if self.multi else self.clean_pieces(self.pieces)
        o.write(tidy_lang("".join(re.sub("[A-Z_]*_EXPORT ","",p) for p in pieces)))
        o.close()
        
  def do_doxygenindex(self, node):
      self.multi = 1
      comps = node.getElementsByTagName('compound')
      for c in comps:
          refid = c.attributes['refid'].value
          if c.attributes['kind'].value in ["example","struct","source","dir","file"]: continue
          filters = ["internal","interface","node"]
          filtered = False          
          for f in filters:
            if f in refid or f.capitalize() in refid: filtered = True
          if "SparsityInterface" in refid: filtered = False
          if filtered: continue

          print(c.attributes['refid'].value, c.attributes['kind'].value)

          fname = refid + '.xml'
          if not os.path.exists(fname):
              fname = os.path.join(self.my_dir,  fname)
          if fname.endswith("cpp.xml"): continue
          if not self.quiet:
              print("parsing file: %s"%fname)
          p = Doxy2SWIG_X(fname, self.include_function_definition, self.quiet,internal=self.internal,deprecated=self.deprecated,merge=self.merge,groupdoc=self.groupdoc)
          p.generate()
          self.pieces.extend(self.clean_pieces(p.pieces))
  
  def do_hruler(self,node):
    self.add_text("\n\n" + "-"*80 + "\n\n")

  def do_heading(self,node):
    level = int(node.attributes['level'].value)-2
    text = astext(node)
    length = len(text)
    self.add_text(text+"\n")
    if level==1:
      self.add_text(("="*length) + "\n\n")
    else:
      self.add_text(("-"*length) + "\n\n")

  def do_htmlonly(self,node):
    if "class='doctest'" in astext(node, escape=False) and self.lang is None:
      raise Exception("%s: \\doctest outside a \\lang group" % self.src)

  # \lang{x} ... \endlang: SWIG keeps the section of its target language, see %feature("docstring:lang")
  def do_casadilang(self, node):
    if self.lang is not None:
      raise Exception("%s: nested \\lang group" % self.src)
    self.lang = node.attributes['name'].value
    self.add_text("\n\n<lang:" + self.lang + ">\n\n")

  def do_casadiendlang(self, node):
    if self.lang is None:
      raise Exception("%s: \\endlang without \\lang" % self.src)
    self.lang = None
    self.add_text("\n\n</lang>\n\n")

  def do_programlisting(self,node):
    self.add_text("\n\n::\n\n")
    for codeline in node.getElementsByTagName("codeline"):
      self.add_text("  " + astext(codeline,strictspacing=True).replace("\n","%%newline%%")+"\n")
    
    
  def do_verbatim(self, node):
    text = node.firstChild.data
    lines = text.split("\n")
    # doxygen keeps '* ' comment prefixes, '*' plus the command's indentation on \snippet{doc} lines,
    # and the comment's indentation in a comment holding a \snippet{doc}
    if all(re.match(r"\s*\*( |$)", l) for l in lines if l.strip()):
      lines = [re.sub(r"^\s*\*", "", l) for l in lines]
    indent = min([len(l) - len(l.lstrip()) for l in lines if l.strip()] or [0])
    text = "\n".join(l[indent:] for l in lines)
    text = "\n".join(["  " +i for i in text.split("\n")])
    text = text.replace("\n","%%newline%%").replace('\\', r'\\\\').replace('"', r'\"')
    self.add_text("\n\n::\n\n")
    self.add_text(text+"\n\n")

  # Google-style sections: napoleon ends them at the first dedented line, so the prose that
  # follows a \param list in the header stays prose (numpy-style sections would swallow it).
  def do_parameterlist(self, node):
    kind = node.attributes['kind'].value
    title = {"param": "Parameters", "exception": "Raises"}.get(kind, kind.capitalize())
    items = []
    for item in node.getElementsByTagName("parameteritem"):
      names = [astext(n).strip() for n in item.getElementsByTagName("parametername")]
      # the bindings take no ind1: it is the language's index base (casadi.i)
      if names == ["ind1"]: continue
      desc = [astext(p).strip().replace("\n", " ") for p in item.getElementsByTagName("parameterdescription")[0].getElementsByTagName("para")]
      items.append(", ".join(names) + ": " + "%%newline%%        ".join(d for d in desc if d))
    if items: self.add_text(["\n\n", title + ":%%newline%%    " + "%%newline%%    ".join(items), "\n\n"])

  def do_simplesect(self, node):
    kind = node.attributes['kind'].value
    text = " ".join(astext(p).strip().replace("\n", " ") for p in node.getElementsByTagName("para"))
    if kind == "return":
      self.add_text(["\n\n", "Returns:%%newline%%    " + text, "\n\n"])
    elif kind == "see":
      self.add_text(["\n\n", "See also: " + text, "\n\n"])
    elif kind in ("author", "authors"):
      self.add_text(["\n\n", "Authors: " + text, "\n\n"])
    elif kind == "since":
      self.add_text(["\n\n", "Since: " + "; ".join(astext(p).strip() for p in node.getElementsByTagName("para")), "\n\n"])
    else:
      Doxy2SWIG.do_simplesect(self, node)

  def parse_Text(self, node):
    # the blank between two inline elements, e.g. adjacent auto-links
    if not node.data.strip() and all(getattr(n, "tagName", None) in ("ref", "computeroutput", "emphasis", "bold", "linebreak") for n in (node.previousSibling, node.nextSibling)):
      self.add_text(" ")
    else:
      Doxy2SWIG.parse_Text(self, node)

  def do_ref(self, node):
    self.add_text(astext(node))  # auto-linked names: no padding, neighbours carry the spaces

  def _list(self, node, bullet):
    lis = [li for li in node.childNodes if getattr(li, "tagName", None) == "listitem"]
    if any(li.getElementsByTagName("verbatim") for li in lis):
      # first paragraph on the bullet, the rest (literal blocks) as paragraphs
      for k, li in enumerate(lis):
        paras = [p for p in li.childNodes if getattr(p, "tagName", None) == "para"]
        self.add_text(["\n", "\n", bullet(k) + " " + astext(paras[0]).replace("\n", " "), "\n", "\n"])
        for p in paras[1:]:
          self.parse(p)
      return
    items = [astext(li).replace("\n", " ") for li in lis]
    self.add_text(["\n", "\n", "%%newline%%".join(bullet(k) + " " + t for k, t in enumerate(items)), "\n", "\n"])

  def do_itemizedlist(self, node):
    self._list(node, lambda k: "-")

  def do_orderedlist(self, node):
    self._list(node, lambda k: "%d." % (k + 1))

  def do_computeroutput(self, node):
    self.add_text(astext(node))  # astext already wraps it in ``...``; neighbours carry the spaces

  def do_includes(self, node):
    pass

  def do_table(self, node):
    caption = node.getElementsByTagName("caption")
    if len(caption)==1:
      self.add_text(">" + astext(caption[0]).encode("ascii","replace").decode("ascii")+"\n\n")
    
    rows = []
    for (i,row) in enumerate(node.getElementsByTagName("row")):
      rows.append([])
      for (j,entry) in enumerate(row.getElementsByTagName("entry")):
        rows[i].append(astext(entry,escape=False).encode("ascii","replace").decode("ascii").replace("&gt;",">").replace("&lt;","<"))
      
    table = texttable.Texttable(max_width=80-4)
    table.add_rows(rows)
    
    d = table.draw()
    d = d.replace('\\', r'\\\\')
    d = d.replace('"', r'\"')
    self.add_text(d)
    self.add_text("\n")
    #print table.draw()
        
    #for row in rows:
    #  self.add_text("*")
    #  r = " "
    #  for col in row:
    #    r+=col+" | "
    #  self.add_text(col[:-1]+"\n")
    #self.generic_parse(node, pad=1)

  def do_compoundname(self, node):
      self.add_text('\n\n')
      data = node.firstChild.data
      self.start_docstring(data)

  def do_compounddef(self, node):
      kind = node.attributes['kind'].value

      if kind in ('class', 'struct'):
          prot = node.attributes['prot'].value
          if prot != 'public':
              return
          names = ('compoundname', 'briefdescription',
                   'detaileddescription', 'includes')
          first = self.get_specific_nodes(node, names)
          for n in names:
              if n in first:
                  self.parse(first[n])
          self.end_docstring()
          for n in node.childNodes:
              if n not in first.values():
                  self.parse(n)
      elif kind in ('file', 'namespace'):
          nodes = node.getElementsByTagName('sectiondef')
          for n in nodes:
              self.parse(n)
      elif kind in ('group',):
          if node.getElementsByTagName('compoundname')[0].firstChild.data.startswith("plugin_"):
            names = ('compoundname', 'briefdescription',
                     'detaileddescription', 'includes')
            first = self.get_specific_nodes(node, names)
            for n in names:
                if n in first:
                    self.parse(first[n])
            self.end_docstring()

  def do_sectiondef(self, node):
      kind = node.attributes['kind'].value
      if kind in ('public-func', 'public-static-func', 'func', 'user-defined', '','friend'):
          self.generic_parse(node)   

  def do_memberdef(self, node):
      prot = node.attributes['prot'].value
      id = node.attributes['id'].value
      kind = node.attributes['kind'].value
      tmp = node.parentNode.parentNode.parentNode
      compdef = tmp.getElementsByTagName('compounddef')[0]
      cdef_kind = compdef.attributes['kind'].value
      location = node.getElementsByTagName('location')[0]
      if "declfile" in location.attributes:
        location = location.attributes['declfile'].value
      else:
        location = location.attributes['file'].value
      if "bodyfile" in node.getElementsByTagName('location')[0].attributes:
          bodylocation = node.getElementsByTagName('location')[0].attributes['bodyfile'].value
          bodystart = int(node.getElementsByTagName('location')[0].attributes['bodystart'].value)
          bodyend = int(node.getElementsByTagName('location')[0].attributes['bodyend'].value)
      line = int(node.getElementsByTagName('location')[0].attributes['line'].value)
      if prot == 'public' and not location.endswith('cpp'):
          first = self.get_specific_nodes(node, ('definition', 'name','argsstring'))

          name = first['name'].firstChild.data
          if name[:8] == 'operator': # Don't handle operators yet.
              return

          if not ('definition' in first) or \
                 kind in ['variable', 'typedef']:
              return


         
            
          anc = node.parentNode.parentNode
          if cdef_kind in ('file', 'namespace'):
              ns_node = anc.getElementsByTagName('innernamespace')
              if not ns_node and cdef_kind == 'namespace':
                  ns_node = anc.getElementsByTagName('compoundname')
              if ns_node:
                  ns = ns_node[0].firstChild.data
                  target = '%s::%s'%(ns, name)
              else:
                  target = '%s '%(name)
          elif cdef_kind in ('class', 'struct'):
              # Get the full function name.
              anc_node = anc.getElementsByTagName('compoundname')
              cname = anc_node[0].firstChild.data
              target = '%s::%s'%(cname, name)

          definition = first['definition'].firstChild.data
          #definition of friends is missing parent class
          if not re.search("::~?\w+(<[ \w]+>)?$",definition):
            print("repair", definition)
            definition = " ".join(definition.split(" ")[:-1]+[target])
          try:
            defn = definition + with_defvals(node, first['argsstring'].firstChild.data)
          except:
            return
            
          meta = {"decl": {"file":location, "line": line}}
          if "bodyfile" in node.getElementsByTagName('location')[0].attributes:
            meta["impl"] = {"file": bodylocation, "lines": (bodystart,bodyend)}
              
          self.start_docstring(target,defn,meta=meta)
          for n in node.childNodes:
              if n not in first.values():
                  self.parse(n)
          self.end_docstring()

  def start_docstring(self,target,origin="huma kavula",meta=None):
    self.active_docstring = (target,origin,meta)
    if target in self.docstringmap:
      self.docstringmap[target].append((origin,[],meta))
    else:
      self.docstringmap[target]= [(origin,[],meta)]
    
  def end_docstring(self):
    self.active_docstring = None
  
  def add_text(self,value):
    self.add_text_counter += 1
    if self.active_docstring is None:
      self.add_text_original(value)
    else:
      #print self.active_docstring, self.docstringmap[self.active_docstring[0]], value
      if type(value) in (list, tuple):
          self.docstringmap[self.active_docstring[0]][-1][1].extend(value)
      else:
          self.docstringmap[self.active_docstring[0]][-1][1].append(value)
    
  def add_text_original(self, value):
      Doxy2SWIG.add_text(self,value)
      
  def generate(self):
      try:
        publicapi = ET.parse(self.src.replace("_internal","_cluttered"))
      except Exception as e:
        publicapi = None
      Doxy2SWIG.generate(self)
      for k, v in self.docstringmap.items():
        if k.startswith("plugin_"):
          self.groupdoc[k] = v[0][1]
          break
        # Group together
        grouped_list = []
        grouped_dict = {}
        emitted_once = set()
        
        def fix_signature(a): return re.sub(" *?= *?(delete|default) *?$","", a.replace("override",""))
        
        for (origin,pieces,meta) in v:
          origin_nostatic = origin.replace("static ","")
          m = list(re.finditer("\[DEPRECATED(:(.*?))?\]","".join(pieces)))
          deprecated = ("" if m[-1].group(2) is None else m[-1].group(2)) if len(m)>0 else None
          
          if origin == "huma kavula" or publicapi is None:
            internal = False
          else:
            internal = True
            if publicapi is not None:
              if publicapi.xpath(".//memberdef[translate(concat(definition,argsstring),' ','')='%s' or translate(concat(definition,argsstring),' ','')='%s']" % (origin_nostatic.replace(" ",""),'static'+origin_nostatic.replace(" ",""))):
                internal = False
          if deprecated is not None: internal = False
          
          if not re.search(r"\b_\w+\(",origin_nostatic) and "(" in origin_nostatic and "~" not in origin_nostatic:
            if origin_nostatic.endswith("=0"):
              swigname = origin_nostatic[:-2]
            else:
              swigname = origin_nostatic
            # Remove return type
            
            nest=0
            sep = 0
            for i,c in enumerate(swigname):
              if c=="<" : nest+=1
              if c==">" : nest-=1
              if c == " " and nest==0: sep = i
              if c=="(" : break
            
            swigname= swigname[sep:]
          else:
            swigname = ""
            
          if meta is not None:
              if len("".join(pieces).strip())>0:
                  pieces = pieces+["Doc source: https://github.com/casadi/casadi/blob/main%s#L%d\n" % (meta["decl"]["file"].replace(stem,""),meta["decl"]["line"])]
                  for dox, dline in snippet_sources(meta["decl"]["file"], meta["decl"]["line"]):
                      pieces = pieces+["Examples source: https://github.com/casadi/casadi/blob/main%s#L%d\n" % (dox.replace(stem,""),dline)]
                  if "impl" in meta:
                      pieces = pieces+["Implementation: https://github.com/casadi/casadi/blob/main%s#L%d-L%d\n" % (meta["impl"]["file"].replace(stem,""),meta["impl"]["lines"][0],meta["impl"]["lines"][1])]
            
          #"INTERNAL": "mark_internal(\"$decl\");"
          #"DEPRECATED": "deprecated(\"%s\");"
          #"UNSAFE": "unsafe(\"%s\");"
                            
          if internal:
            pieces = ["[INTERNAL] "] + pieces
            if "*" not in swigname and swigname not in self.internal:
            # self.internal.add("%rename(\"_internal_%s\") " + swigname + ";")
            #  print swigname
              #self.internal.add("%pythonprepend " + swigname + " %{\n _mark_internal() \n%}")
              self.internal[swigname] = "%exception " + swigname + " {\n CATCH_OR_NOT(INTERNAL_MSG() $action) \n}"
          else:
            self.internal[swigname] = ""
            
          if deprecated is not None:
            self.deprecated[swigname] = "%exception " + swigname + " {\n CATCH_OR_NOT(DEPRECATED_MSG(\"%s\") $action)\n}" % deprecated
          else:
            self.deprecated[swigname] = ""
              
          total = u"".join(pieces)
          totalnowrap = total.replace("\n"," ")
          if (aliases["noswig"] in totalnowrap) or (aliases["nopython"] in totalnowrap):
             print("skipping", origin)
             continue
          if self.merge and not total.strip():
             continue  # undocumented overload, e.g. an explicit specialization (doxygen >= 1.9.2)
          if total in grouped_dict:
             grouped_dict[total][0].append(origin)
          else:
             grouped_dict[total] = ([origin],pieces)
             grouped_list.append(grouped_dict[total])
          if not self.merge:
            # Doxygen copies a shared doc block onto every overload; SWIG would concatenate the
            # copies into one docstring, so emit the text only for the first overload
            key = re.sub(r"(Doc source|Examples source|Implementation):[^\n]*\n?", "", total)
            if key in emitted_once and len(key.strip()) > 0:
              continue
            emitted_once.add(key)
            target = fix_signature(swigname if len(swigname)>0 else k)
            self.doc_target(target, pieces)
        if self.merge and grouped_list:
          target = fix_signature(k)
          
          if len(grouped_list)==1:
            self.doc_target(target, grouped_list[0][1])
          else:
            pieces = []
            for (origin,pieces) in grouped_list:
              if len(u"".join(pieces).rstrip())>0:
                pieces+=["\n"]+["\n>  " + o.replace('"',r'\"') + '\n'  for o in origin] + ["-"*(80-8) + "\n"] + pieces + ["\n"]
            pieces+=["\";\n","\n"]
            self.doc_target(target, pieces)


  def doc_target(self,target,content,correction=True):
    if len("".join(content).strip()) > 0: 
      self.add_text_original(["%feature(\"docstring\") ", target, " \"\n\n"]+content+["\";\n","\n"])
    if not correction: return
  def doc_target(self,target,content,correction=True):
    # SWIG wraps Matrix<Scalar> only as its DM/SX instantiations: target those explicitly
    if correction and re.match(r"\s*casadi::Matrix\s*(<\s*Scalar\s*>)?\s*::", target) and len("".join(content).strip()) > 0:
      for inst in ["double", "casadi::SXElem"]:
        t = re.sub(r"\bMatrix\s*<\s*Scalar\s*>", "Matrix< %s >" % inst, target)
        t = re.sub(r"\bScalar\b", inst, re.sub(r"^(\s*casadi::)Matrix\s*::", r"\1Matrix< %s >::" % inst, t))
        self.add_text_original(["%feature(\"docstring\") ", t, " \"\n\n"]+content+["\";\n","\n"])
    # Doxygen files Matrix docs under the SX/DM typedefs when a specialization exists
    m_td = re.match(r"(\s*casadi::)(SX|DM)::", target)
    if correction and m_td and len("".join(content).strip()) > 0:
      for inst in ["double", "casadi::SXElem"]:
        t = target.replace(m_td.group(0), m_td.group(1) + "Matrix< %s >::" % inst, 1)
        self.add_text_original(["%feature(\"docstring\") ", t, " \"\n\n"]+content+["\";\n","\n"])
    labels = ["SparsityInterface","Matrix","GenericMatrix","GenericExpression"]
    for label in labels:
      target = re.sub(r"\b" + label + " *<[\w ]+>",label+"Common", target)
    for label in labels:
      target = re.sub(r"\b" + label + r"\b",label+"Common", target)
     

    if len("".join(content).strip()) > 0: 
      self.add_text_original(["%feature(\"docstring\") ", target, " \"\n\n"]+content+["\";\n","\n"])
    if not correction or "Internal" in target or "::" not in target: return
    m = re.search(r"\b(\w+)\(",target)
    cls = target.split("(")[0].split("::")[-2].replace(" ", "") if target.split("(")[0].count("::") >= 2 else ""
    if m and cls.startswith(tool_classes):  # skip namespace helpers and unrelated class members
      name = renamed_tools.get(m.group(1), m.group(1))
      if name in expression_tools and name not in self.routed:
        content = [c.replace("[INTERNAL]","") for c in content]
        if "Functions called by friend functions defined" in " ".join(content):
            content = []
        content = [re.sub("Functions called by friend functions defined (here|for +\w+)\.?","",c) for c in content]
        if "".join(content).strip(): self.routed.add(name)
        self.doc_target("casadi::casadi_" + name, content,correction=False)
        target = target.split("(")[0]
        target = "::".join(target.split("::")[:-1])
        self.doc_target(target + "::casadi_" + name, content,correction=False)

def convert(input, output,  include_function_definition=True, quiet=False,internal=None,deprecated=None,merge=False,groupdoc=None):
    p = Doxy2SWIG_X(input, include_function_definition, quiet,internal=internal,deprecated=deprecated,merge=merge,groupdoc=groupdoc)
    p.generate()
    p.write(output)

    
if __name__ == '__main__':
    usage = __doc__
    parser = optparse.OptionParser(usage)
    parser.add_option("-n", '--no-function-definition',
                      action='store_true',
                      default=False,
                      dest='func_def',
                      help='do not include doxygen function definitions')
    parser.add_option("-q", '--quiet',
                      action='store_true',
                      default=False,
                      dest='quiet',
                      help='be quiet and minimize output')
                      
    parser.add_option("-m", '--merge',
                      action='store_true',
                      default=False,
                      dest='merge',
                      help='merge overloaded names')
    
    options, args = parser.parse_args()
    if len(args) != 4:
        parser.error("error: no input and output specified")
    
    internal = dict()
    deprecated = dict()
    groupdoc = dict()
    convert(args[0], args[1], False, options.quiet,internal=internal,deprecated=deprecated,merge=options.merge,groupdoc=groupdoc)
    open(args[2],'w').write("\n".join(sorted(filter(lambda x: len(x)>0, internal.values()))))
    open(args[3],'w').write("\n".join(sorted(filter(lambda x: len(x)>0, deprecated.values()))))
    import pickle
    filemap = pickle.load(open('filemap.pkl','rb'))
    
    for k,v in groupdoc.items():
      fn,n = filemap[k]
      f = open(fn.replace(".hpp","_meta.cpp"),"w")
      f.write(open('../../../misc/license_header.txt','r').read())
      f.write("""
/// \\cond INTERNAL
      #include "%s"
      #include <string>

      const std::string %s::meta_doc=
      """ % (fn.split("/")[-1],n,))
      
      for p in "".join(v).split("\n"):
        f.write('"')
        f.write(p.replace('%%newline%%','\\n"\n"')+"\\n")
        f.write('"\n')
      f.write(';\n/// \\endcond\n')
      f.close()
