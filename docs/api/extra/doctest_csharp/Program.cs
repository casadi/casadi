// Usage: DoctestCsharp <in.json> <out.json>
// in: [[name, [src, ...]], ...]; out: [[got, ...], ...]. Each block runs in a fresh script state;
// an example's output is what it prints plus its value (csi style: a trailing expression without ';').
using System;
using System.Collections;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Runtime.CompilerServices;
using System.Text.Json;
using Microsoft.CodeAnalysis;
using Microsoft.CodeAnalysis.CSharp;
using Microsoft.CodeAnalysis.CSharp.Scripting;
using Microsoft.CodeAnalysis.CSharp.Syntax;
using Microsoft.CodeAnalysis.Scripting;

static class Program {
  static string Show(object v) {
    switch (v) {
      case null: return "null";
      case string s: return "\"" + s + "\"";
      case bool b: return b ? "true" : "false";
      case double d: return d.ToString("R", CultureInfo.InvariantCulture);
      case float f: return f.ToString("R", CultureInfo.InvariantCulture);
      case IDictionary m:
        var kv = new List<string>();
        foreach (DictionaryEntry e in m) kv.Add(e.Key + ": " + Show(e.Value));
        return "{" + string.Join(", ", kv) + "}";
      case ITuple t:
        return "(" + string.Join(", ", Enumerable.Range(0, t.Length).Select(i => Show(t[i]))) + ")";
      case IEnumerable l when v.GetType().Namespace != "CasADi":
        return "[" + string.Join(", ", l.Cast<object>().Select(Show)) + "]";
      default: return Convert.ToString(v, CultureInfo.InvariantCulture);
    }
  }

  static int Main(string[] args) {
    CultureInfo.DefaultThreadCurrentCulture = CultureInfo.InvariantCulture;
    CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
    var blocks = JsonSerializer.Deserialize<List<List<JsonElement>>>(File.ReadAllText(args[0]));
    var opts = ScriptOptions.Default
      .AddReferences(typeof(CasADi.ca).Assembly)
      .AddImports("System", "System.Collections.Generic", "System.Linq", "CasADi");
    var stdout = Console.Out;
    var results = new List<List<string>>();
    foreach (var b in blocks) {
      var got = new List<string>();
      ScriptState<object> state = null;
      foreach (var src in b[1].EnumerateArray().Select(x => x.GetString())) {
        var w = new StringWriter();
        Console.SetOut(w);
        try {
          state = state == null ? CSharpScript.RunAsync(src, opts).Result : state.ContinueWithAsync(src).Result;
          var r = state.ReturnValue;
          var printed = w.ToString();
          // a value only for a trailing non-void expression, as in csi
          got.Add(printed + (HasValue(state.Script) ? Show(r) : ""));
        } catch (Exception e) {
          var x = e is AggregateException a && a.InnerException != null ? a.InnerException : e;
          got.Add(w.ToString() + x.GetType().FullName + ": " + x.Message);
        }
        Console.SetOut(stdout);
      }
      results.Add(got);
    }
    File.WriteAllText(args[1], JsonSerializer.Serialize(results));
    return 0;
  }


  // A trailing expression without ';' that is not void
  static bool HasValue(Script script) {
    var c = script.GetCompilation();
    var tree = c.SyntaxTrees.Single();
    var last = tree.GetRoot().ChildNodes().OfType<GlobalStatementSyntax>().LastOrDefault();
    if (!(last?.Statement is ExpressionStatementSyntax e) || !e.SemicolonToken.IsMissing) return false;
    var t = c.GetSemanticModel(tree).GetTypeInfo(e.Expression).Type;
    return t == null || t.SpecialType != SpecialType.System_Void;
  }
}
