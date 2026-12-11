// Docstrings keep the \lang groups of the target language
%feature("docstring:lang", "csharp");

// Indexing helpers of the matrix classes: get/set by Slice, IM, Sparsity and integers (0-based),
// behind the C# indexers of casadi_dotnet_decl.i
%define %dotnet_index_pair(Type, R, C)
    Type get(const R& rr, const C& cc) const {
      Type m;
      $self->get(m, false, rr, cc);
      return m;
    }
    void set(const R& rr, const C& cc, const Type& m) { $self->set(m, false, rr, cc); }
%enddef
%define %matrix_helpers(Type, xIndex)
    Type get(const casadi::Slice& rr) const {
      Type m;
      $self->get(m, false, rr);
      return m;
    }
    Type get(const casadi::Matrix<casadi_int>& rr) const {
      Type m;
      $self->get(m, false, rr);
      return m;
    }
    Type get(const casadi::Sparsity& sp) const {
      Type m;
      $self->get(m, false, sp);
      return m;
    }
    void set(const casadi::Slice& rr, const Type& m) { $self->set(m, false, rr); }
    void set(const casadi::Matrix<casadi_int>& rr, const Type& m) { $self->set(m, false, rr); }
    void set(const casadi::Sparsity& sp, const Type& m) { $self->set(m, false, sp); }
    %dotnet_index_pair(Type, casadi::Slice, casadi::Slice)
    %dotnet_index_pair(Type, casadi::Slice, casadi::Matrix<casadi_int>)
    %dotnet_index_pair(Type, casadi::Matrix<casadi_int>, casadi::Slice)
    %dotnet_index_pair(Type, casadi::Matrix<casadi_int>, casadi::Matrix<casadi_int>)
    Type get_nz(const casadi::Slice& kk) const {
      Type m;
      $self->get_nz(m, false, kk);
      return m;
    }
    Type get_nz(const casadi::Matrix<casadi_int>& kk) const {
      Type m;
      $self->get_nz(m, false, kk);
      return m;
    }
    void set_nz(const casadi::Slice& kk, const Type& m) { $self->set_nz(m, false, kk); }
    void set_nz(const casadi::Matrix<casadi_int>& kk, const Type& m) { $self->set_nz(m, false, kk); }
%enddef

// Zero-argument getters as C# properties: opti.f, opti.x, sol.opti
%define make_property(class, name, type)
  %feature("dotnet:property") class ## :: ## name;
%enddef

// Type names in error messages and docs
  #define L_INT "long"
  #define L_BOOL "bool"
  #define LPAIR(A,B) "(" A "," B ")"
  #define L_DOUBLE "double"
  #define L_DICT "IDictionary<string,object>"
  #define LDICT(ARG) "IDictionary<string," ARG ">"
  #define LL "IEnumerable<"
  #define LR ">"
  #define L_STR "string"
  #define LABEL LPAIR(L_INT, L_INT)
