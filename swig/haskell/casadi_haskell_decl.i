// Docstrings keep the \lang groups of the target language; Haddock shows the signature, so no prototypes
%feature("docstring:lang", "haskell");
%feature("customdoc:main", "$brief\n\n$main");
%feature("customdoc:group", "\n$main\n");

// Haskell types accepted where casadi converts (see the traits)
%typemap(hsaccept) casadi::Matrix<double> "DM | Sparsity | Double | Int | Bool | [Double] | [Int] | [[Double]]"
%typemap(hsaccept) casadi::Matrix<casadi::SXElem> "SX | DM | Sparsity | Double | Int | Bool | [Double] | [Int] | [[Double]]"
%typemap(hsaccept) casadi::MX "MX | DM | Sparsity | Double | Int | Bool | [Double] | [Int] | [[Double]]"
%typemap(hstype) casadi::Matrix<casadi_int> "DM"
%typemap(hsaccept) casadi::Matrix<casadi_int> "Int | [Int] | [[Int]] | Sparsity"
%typemap(hstype) casadi::SXElem "SX"
%typemap(hsaccept) casadi::SXElem "SX | Double | Int"
%typemap(hsaccept) casadi::Slice "Slice | Int"
%typemap(hstype) casadi::GenericType "Value"
%typemap(hsaccept) casadi::GenericType "Any"
// (nrow, ncol) pairs duplicate two-integer overloads
%typemap(hsaccept) std::pair<casadi_int, casadi_int> ""

// Numeric evaluation returns Either, symbolic evaluation (callSymbolic) cannot fail but by a bug
%feature("hs:either") casadi::Function::call(const std::vector<DM>&, std::vector<DM>&, bool, bool) const;
%feature("hs:either") casadi::Function::call(const DMDict&, DMDict&, bool, bool) const;

// Generic code over the matrix types: Matrix m
%feature("hs:class", "Matrix") casadi::Matrix<double>;
%feature("hs:class", "Matrix") casadi::Matrix<casadi::SXElem>;
%feature("hs:class", "Matrix") casadi::MX;
%feature("hs:class:super", "Floating m, Show m, MatrixSupport m") casadi::MX;

// Pure: expressions, sparsity patterns and functions; side effects stay in IO
%feature("hs:pure");
%feature("hs:pure", "0") casadi::Opti;
%feature("hs:pure", "0") casadi::OptiSol;
%feature("hs:pure", "0") casadi::OptiAdvanced;
%feature("hs:pure", "0") casadi::DaeBuilder;
%feature("hs:pure", "0") casadi::Callback;
%feature("hs:pure", "0") casadi::Importer;
%feature("hs:pure", "0") casadi::XmlFile;
%feature("hs:pure", "0") casadi::FileSerializer;
%feature("hs:pure", "0") casadi::FileDeserializer;
%feature("hs:pure", "0") casadi::StringSerializer;
%feature("hs:pure", "0") casadi::StringDeserializer;
%feature("hs:pure", "0") casadi::SerializerBase;
%feature("hs:pure", "0") casadi::DeserializerBase;
%feature("hs:pure", "0") casadi::GraphBuilder;
%feature("hs:pure", "0") casadi::FunctionBuffer;
%feature("hs:pure", "0") casadi::NlpBuilder;
%feature("hs:pure", "0") casadi::Resource;
%feature("hs:pure", "0") casadi::GlobalOptions;
// A fresh symbol or random numbers each call; global state
%feature("hs:pure", "0") sym;
%feature("hs:pure", "0") sym_vec;
%feature("hs:pure", "0") sym_mat;
%feature("hs:pure", "0") sym_vec_list;
%feature("hs:pure", "0") sym_vec_list_list;
%feature("hs:pure", "0") rand;
%feature("hs:pure", "0") rng;
%feature("hs:pure", "0") set_precision;
%feature("hs:pure", "0") set_width;
%feature("hs:pure", "0") set_scientific;
%feature("hs:pure", "0") set_max_depth;
// Output and files
%feature("hs:pure", "0") disp;
%feature("hs:pure", "0") spy;
%feature("hs:pure", "0") print_dense;
%feature("hs:pure", "0") print_sparse;
%feature("hs:pure", "0") print_scalar;
%feature("hs:pure", "0") print_vector;
%feature("hs:pure", "0") print_ptr;
%feature("hs:pure", "0") print_options;
%feature("hs:pure", "0") print_option;
%feature("hs:pure", "0") print_dimensions;
%feature("hs:pure", "0") generate;
%feature("hs:pure", "0") generate_dependencies;
%feature("hs:pure", "0") generate_in;
%feature("hs:pure", "0") generate_out;
%feature("hs:pure", "0") save;
%feature("hs:pure", "0") export_code;
%feature("hs:pure", "0") load;
%feature("hs:pure", "0") to_file;
%feature("hs:pure", "0") from_file;
// Changes with every evaluation
%feature("hs:pure", "0") stats;

// A Haskell override interrupted by an asynchronous exception (UserInterrupt, from Ctrl-C or killThread)
// interrupts casadi, as KeyboardInterrupt in a Python callback: the solve stops
%feature("director:cancel") "throw casadi::KeyboardInterruptException();";

%rename(call_symbolic) casadi::Function::call(const std::vector<SX>&, std::vector<SX>&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const std::vector<MX>&, std::vector<MX>&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const SXDict&, SXDict&, bool, bool) const;
%rename(call_symbolic) casadi::Function::call(const MXDict&, MXDict&, bool, bool) const;
%include "guest/casadi_guest_names.i"
// Overridden from Haskell through the Impl record; the wrapper calls the C++ implementation
%rename(eval_dm) casadi::Callback::eval;

// Opti values return as DM
%typemap(out, doc="DM", noblock=1, fragment="casadi_all") casadi::native_DM {
  if(!($result = swig::from< casadi::DM >($1))) SWIG_exception_fail(SWIG_TypeError,"Failed to convert output to type 'DM'.");
}

// Hand-written instances next to the generated types
%insert("haskell") "haskell/casadi_instances.hs"
%insert("hstop") "haskell/casadi_top.hs"
