/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
 *
 *    CasADi is free software; you can redistribute it and/or
 *    modify it under the terms of the GNU Lesser General Public
 *    License as published by the Free Software Foundation; either
 *    version 3 of the License, or (at your option) any later version.
 *
 *    CasADi is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *    Lesser General Public License for more details.
 *
 *    You should have received a copy of the GNU Lesser General Public
 *    License along with CasADi; if not, write to the Free Software
 *    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 */


#ifndef CASADI_SERIALIZER_HPP
#define CASADI_SERIALIZER_HPP

#include <memory>
#include <set>
#include <sstream>
#include <unordered_map>

namespace casadi {

  class Slice;
  class Linsol;
  class Sparsity;
  class Function;
  class MX;
  class SXElem;
  class GenericType;
  class Importer;
  class DeserializerBase;



  class CASADI_EXPORT SerializerBase {
    friend class DeserializerBase;
  public:
#ifndef SWIG
    SerializerBase(std::unique_ptr<std::ostream> stream, const Dict& opts = Dict());
#endif // SWIG
    ~SerializerBase();
    void pack(const Sparsity& e);
    void pack(const MX& e);
    void pack(const Matrix<double>& e);
    void pack(const Matrix<SXElem>& e);
    void pack(const Linsol& e);
    void pack(const Function& e);
    void pack(const GenericType& e);
    void pack(const casadi_int& e);
    void pack(const double& e);
    void pack(const std::string& e);
    void pack(const std::vector<Sparsity>& e);
    void pack(const std::vector<MX>& e);
    void pack(const std::vector< Matrix<double> >& e);
    void pack(const std::vector< Matrix<SXElem> >& e);
    void pack(const std::vector<Linsol>& e);
    void pack(const std::vector<Function>& e);
    void pack(const std::vector<GenericType>& e);
    void pack(const std::vector<casadi_int>& e);
    void pack(const std::vector<double>& e);
    void pack(const std::vector<std::string>& e);



    enum SerializationType {
      SERIALIZED_SPARSITY,
      SERIALIZED_MX_v1,
      SERIALIZED_DM,
      SERIALIZED_SX_v1,
      SERIALIZED_LINSOL,
      SERIALIZED_FUNCTION,
      SERIALIZED_GENERICTYPE,
      SERIALIZED_INT,
      SERIALIZED_DOUBLE,
      SERIALIZED_STRING,
      SERIALIZED_SPARSITY_VECTOR,
      SERIALIZED_MX_VECTOR_v1,
      SERIALIZED_DM_VECTOR,
      SERIALIZED_SX_VECTOR_v1,
      SERIALIZED_LINSOL_VECTOR,
      SERIALIZED_FUNCTION_VECTOR,
      SERIALIZED_GENERICTYPE_VECTOR,
      SERIALIZED_INT_VECTOR,
      SERIALIZED_DOUBLE_VECTOR,
      SERIALIZED_STRING_VECTOR,
      SERIALIZED_MX,
      SERIALIZED_SX,
      SERIALIZED_MX_VECTOR,
      SERIALIZED_SX_VECTOR
    };

    static std::string type_to_string(SerializationType type);

    void connect(DeserializerBase & s);
    void reset();

  protected:
    SerializingStream& serializer();
    std::unique_ptr<std::ostream> sstream_;
    std::unique_ptr<SerializingStream> serializer_;
  };

  class CASADI_EXPORT DeserializerBase {
    friend class SerializerBase;
  public:
#ifndef SWIG
    DeserializerBase(std::unique_ptr<std::istream> stream);
#endif // SWIG
    ~DeserializerBase();

    SerializerBase::SerializationType pop_type();

    Sparsity blind_unpack_sparsity();
    MX blind_unpack_mx();
    MX blind_unpack_mx_v1();
    Matrix<double> blind_unpack_dm();
    Matrix<SXElem> blind_unpack_sx();
    Matrix<SXElem> blind_unpack_sx_v1();
    Linsol blind_unpack_linsol();
    Function blind_unpack_function();
    GenericType blind_unpack_generictype();
    casadi_int blind_unpack_int();
    double blind_unpack_double();
    std::string blind_unpack_string();
    std::vector<Sparsity> blind_unpack_sparsity_vector();
    std::vector<MX> blind_unpack_mx_vector();
    std::vector<MX> blind_unpack_mx_vector_v1();
    std::vector< Matrix<double> > blind_unpack_dm_vector();
    std::vector< Matrix<SXElem> > blind_unpack_sx_vector();
    std::vector< Matrix<SXElem> > blind_unpack_sx_vector_v1();
    std::vector<Linsol> blind_unpack_linsol_vector();
    std::vector<Function> blind_unpack_function_vector();
    std::vector<GenericType> blind_unpack_generictype_vector();
    std::vector<casadi_int> blind_unpack_int_vector();
    std::vector<double> blind_unpack_double_vector();
    std::vector<std::string> blind_unpack_string_vector();

    Sparsity unpack_sparsity();
    MX unpack_mx();
    Matrix<double> unpack_dm();
    Matrix<SXElem> unpack_sx();
    Linsol unpack_linsol();
    Function unpack_function();
    GenericType unpack_generictype();
    casadi_int unpack_int();
    double unpack_double();
    std::string unpack_string();
    std::vector<Sparsity> unpack_sparsity_vector();
    std::vector<MX> unpack_mx_vector();
    std::vector< Matrix<double> > unpack_dm_vector();
    std::vector< Matrix<SXElem> > unpack_sx_vector();
    std::vector<Linsol> unpack_linsol_vector();
    std::vector<Function> unpack_function_vector();
    std::vector<GenericType> unpack_generictype_vector();
    std::vector<casadi_int> unpack_int_vector();
    std::vector<double> unpack_double_vector();
    std::vector<std::string> unpack_string_vector();

    void connect(SerializerBase & s);
    void reset();

  protected:
    DeserializingStream& deserializer();
    std::unique_ptr<std::istream> dstream_;
    std::unique_ptr<DeserializingStream> deserializer_;
  };

  class CASADI_EXPORT StringSerializer : public SerializerBase {
  public:
    /** \brief Advanced serialization of CasADi objects
     * 
     * This class is intended for advanced users that want to circumvent the restrictions
     * of standard pickling/matlab save load, ie no raw SX/MX symbols allowed.
     * 
     * \lang{python}
     * \doctest
     * >>> x = SX.sym('x')
     * >>> s = StringSerializer()
     * >>> s.pack(x)
     * >>> s.pack(sin(x))
     * >>> data = s.encode()
     * >>> s = StringDeserializer(data)
     * >>> a = s.unpack()
     * >>> b = s.unpack()
     * >>> a, b
     * (SX(x), SX(sin(x)))
     * \enddoctest
     * \endlang
     *
     * \lang{matlab}
     * \doctest
     * >> x = SX.sym('x');
     * >> s = StringSerializer();
     * >> s.pack(x);
     * >> s.pack(sin(x));
     * >> data = s.encode();
     * >> s = StringDeserializer(data);
     * >> a = s.unpack();
     * >> b = s.unpack();
     * >> a, b
     * x
     * sin(x)
     * \enddoctest
     * \endlang
     *
     * \lang{julia}
     * \doctest
     * julia> x = ca.SX.sym("x");
     * julia> s = ca.StringSerializer();
     * julia> ca.pack(s, x)
     * julia> ca.pack(s, sin(x))
     * julia> data = ca.encode(s);
     * julia> s = ca.StringDeserializer(data);
     * julia> a = ca.unpack(s);
     * julia> b = ca.unpack(s);
     * julia> a, b
     * (x, sin(x))
     * \enddoctest
     * \endlang
     *
     * \lang{java}
     * \doctest
     * jshell> SX x = SX.sym("x");
     * jshell> StringSerializer s = ca.StringSerializer();
     * jshell> s.pack(x)
     * jshell> s.pack(ca.sin(x))
     * jshell> String data = s.encode();
     * jshell> StringDeserializer s = ca.StringDeserializer(data);
     * jshell> Object a = s.unpack();
     * jshell> Object b = s.unpack();
     * jshell> a
     * x
     * jshell> b
     * sin(x)
     * \enddoctest
     * \endlang
     *
     * \lang{javascript}
     * \doctest
     * > const x = ca.SX.sym("x");
     * > const s = ca.StringSerializer();
     * > s.pack(x);
     * > s.pack(ca.sin(x));
     * > const data = s.encode();
     * > const d = ca.StringDeserializer(data);
     * > const a = d.unpack();
     * > const b = d.unpack();
     * > [a, b]
     * [ x, sin(x) ]
     * \enddoctest
     * \endlang
     *
     * \lang{csharp}
     * \doctest
     * > SX x = SX.sym("x");
     * > var s = ca.StringSerializer();
     * > s.pack(x);
     * > s.pack(ca.sin(x));
     * > string data = s.encode();
     * > var d = ca.StringDeserializer(data);
     * > var a = d.unpack();
     * > var b = d.unpack();
     * > (a, b)
     * (x, sin(x))
     * \enddoctest
     * \endlang
     *
     * \lang{rust}
     * \doctest
     * let x = ca::SX::sym("x");
     * let s = ca::StringSerializer::default();
     * s.pack(&x);
     * s.pack(ca::sin(&x));
     * let data = s.encode();
     * let s = ca::StringDeserializer::new(data);
     * let a = s.unpack_sx();
     * let b = s.unpack_sx();
     * println!("{:?}", (a, b));
     * //> (x, sin(x))
     * \enddoctest
     * \endlang
     *
     * Note:
     *  Saving SX/MX objects individually has a substantial overhead
     *  (both time and length of encoded string).
     *  You are encouraged to use the vector/list variants of 'save' for SX/MX to reduce
     *  the overhead.
     * 
     * 
     * \see Function::save, Function::serialize, StringDeserializer, FileSerializer
     *
        \identifier{7o} */
    StringSerializer(const Dict& opts = Dict());
    ~StringSerializer();

    /** \brief Returns a string that holds the serialized objects
     * 
     * As a side effect, this method clears the internal buffer

        \identifier{7p} */
    std::string encode();
  };

  class CASADI_EXPORT FileSerializer : public SerializerBase {
  public:
    /** \brief Advanced serialization of CasADi objects
     * 
     * \see StringSerializer, FileDeserializer

        \identifier{7q} */
    FileSerializer(const std::string& fname, const Dict& opts = Dict());
    ~FileSerializer();
  };

  class CASADI_EXPORT StringDeserializer : public DeserializerBase {
  public:

    /** \brief Advanced deserialization of CasADi objects
     * 
     * \see StringDeserializer

        \identifier{7r} */
    StringDeserializer(const std::string& string="");
    ~StringDeserializer();


    /** \brief Sets the string to deserialize objects from

        \identifier{7s} */
    void decode(const std::string& string);
  };

  class CASADI_EXPORT FileDeserializer : public DeserializerBase {
  public:
     /** \brief Advanced deserialization of CasADi objects
     * 
     * \see FileSerializer

         \identifier{7t} */
    FileDeserializer(const std::string& fname);
    ~FileDeserializer();
  };

} // namespace casadi

#endif // CASADI_SERIALIZER_HPP
