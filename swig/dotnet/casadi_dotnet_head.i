// Data structure in the target language holding data
#define GUESTOBJECT SwigRV
#define CASADI_NOT_NONE(p) !p || p->kind != SWIG_RV_NIL

// C# types of the casadi types without a proxy class of their own
%typemap(cstype) casadi::Matrix<casadi_int> "DM"
%typemap(cstype) casadi::SXElem "SX"
%typemap(cstype) casadi::GenericType "object"
// Results by name are the named dictionary types of casadi_dotnet_decl.i
%typemap(csouttype) std::map<std::string, casadi::Matrix<double> > "DMDict"
%typemap(csouttype) std::map<std::string, casadi::Matrix<casadi::SXElem> > "SXDict"
%typemap(csouttype) std::map<std::string, casadi::MX> "MXDict"
// Host values (DM.full(), DM.sparse()) as their natural C# value
%typemap(cstype) SwigRV "object"
