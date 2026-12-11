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


#include "sx_node.hpp"
#include "serializing_stream.hpp"
#include "unary_sx.hpp"
#include "binary_sx.hpp"
#include "constant_sx.hpp"
#include "symbolic_sx.hpp"
#include "call_sx.hpp"
#include "output_sx.hpp"

#include <limits>
#include <stack>

/// \cond INTERNAL
namespace casadi {

  SXNode::SXNode() {
    count = 0;
    temp = 0;
  }

  SXNode::~SXNode() {
    #ifdef WITH_REFCOUNT_WARNINGS
    // Make sure that this is there are no scalar expressions pointing to it when it is destroyed
    if (count!=0) {
      // Note that casadi_assert_warning cannot be used in destructors
      std::cerr << "Reference counting failure." <<
                   "Possible cause: Circular dependency in user code." << std::endl;
    }
    #endif // WITH_REFCOUNT_WARNINGS
  }

  double SXNode::to_double() const {
    return std::numeric_limits<double>::quiet_NaN();
  }

  casadi_int SXNode::to_int() const {
    casadi_error("to_int not defined for " + class_name());
  }

  Function SXNode::which_function() const {
    casadi_error("'which_function' not defined for class " + class_name());
  }

  casadi_int SXNode::which_output() const {
    casadi_error("'which_output' not defined for class " + class_name());
  }

  bool SXNode::is_equal(const SXNode* node, casadi_int depth) const {
    return false;
  }

  const std::string& SXNode::name() const {
    casadi_error("'name' not defined for " + class_name());
  }

  const SXElem& SXNode::dep(casadi_int i) const {
    casadi_error("'dep' not defined for " + class_name());
  }

  SXElem& SXNode::dep(casadi_int i) {
    casadi_error("'dep' not defined for " + class_name());
  }

  void SXNode::disp(std::ostream& stream, bool more) const {
    // Find out which noded can be inlined
    std::map<const SXNode*, casadi_int> nodeind;
    can_inline(nodeind);

    // Print expression
    std::vector<std::string> intermed;
    std::string s = print_compact(nodeind, intermed);

    // Print intermediate expressions
    for (casadi_int i=0; i<intermed.size(); ++i)
      stream << "@" << (i+1) << "=" << intermed[i] << ", ";

    // Print this
    stream << s;
  }

  bool SXNode::marked() const {
    return temp<0;
  }

  void SXNode::mark() const {
    temp = -temp-1;
  }

  void SXNode::can_inline(std::map<const SXNode*, casadi_int>& nodeind) const {
    // Add or mark node in map
    std::map<const SXNode*, casadi_int>::iterator it=nodeind.find(this);
    if (it==nodeind.end()) {
      // First time encountered, mark inlined
      nodeind.insert(it, std::make_pair(this, 0));

      // Handle dependencies with recursion
      for (casadi_int i=0; i<n_dep(); ++i) {
        dep(i)->can_inline(nodeind);
      }
    } else if (it->second==0 && op()!=OP_PARAMETER) {
      // Node encountered before, do not inline (except if symbolic primitive)
      it->second = -1;
    }
  }

  std::string SXNode::print_compact(std::map<const SXNode*, casadi_int>& nodeind,
                                   std::vector<std::string>& intermed) const {
    // Get reference to node index
    casadi_int& ind = nodeind[this];

    // If positive, already in intermediate expressions
    if (ind>0) {
      std::stringstream ss;
      ss << "@" << ind;
      return ss.str();
    }

    std::string s;
    if (op()==OP_CALL) {
      const Function& f = which_function();
      // Get expressions for dependencies
      s = which_function().name() + "(";

      casadi_int k = 0;
      for (casadi_int i=0; i<f.n_in(); ++i) {
        if (f.nnz_in(i)>1) s += "[";
        for (casadi_int j=0; j<f.nnz_in(i); ++j) {
          s += dep(k++)->print_compact(nodeind, intermed);
          if (j<f.nnz_in(i)-1) s+=",";
        }
        if (f.nnz_in(i)>1) s += "]";
        if (i<f.n_in()-1) s+=",";
      }
      s += ")";
    } else {
      // Get expressions for dependencies
      std::string arg[2];
      for (casadi_int i=0; i<n_dep(); ++i) {
        arg[i] = dep(i)->print_compact(nodeind, intermed);
      }

      // Get expression for this
      s = print(arg[0], arg[1]);
    }

    // Decide what to do with the expression
    if (ind==0) {
      // Inline expression
      return s;
    } else {
      // Add to list of intermediate expressions and return reference
      intermed.push_back(s);
      ind = intermed.size(); // For subsequent references
      std::stringstream ss;
      ss << "@" << ind;
      return ss.str();
    }
  }

  void SXNode::safe_delete(SXNode* n) {
    // Quick return if more owners
    if (n->count>0) return;
    // Delete straight away if it doesn't have any dependencies
    if (!n->n_dep()) {
      delete n;
      return;
    }
    // Stack of expressions to be deleted
    std::stack<SXNode*> deletion_stack;
    // Add the node to the deletion stack
    deletion_stack.push(n);
    // Process stack
    while (!deletion_stack.empty()) {
      // Top element
      SXNode *t = deletion_stack.top();
      // Check if the top element has dependencies with dependencies
      bool added_to_stack = false;
      for (casadi_int c2=0; c2<t->n_dep(); ++c2) { // for all dependencies of the dependency
        // Get the node of the dependency of the top element
        // and remove it from the smart pointer
        SXNode *n2 = t->dep(c2).assignNoDelete(casadi_limits<SXElem>::nan);
        // Check if this is the only reference to the element
        if (n2->count == 0) {
          // Check if unary or binary
          if (!n2->n_dep()) {
            // Delete straight away if not binary
            delete n2;
          } else {
            // Add to deletion stack
            deletion_stack.push(n2);
            added_to_stack = true;
          }
        }
      }
      // Delete and pop from stack if nothing added to the stack
      if (!added_to_stack) {
        delete deletion_stack.top();
        deletion_stack.pop();
      }
    }
  }

  SXElem SXNode::get_output(casadi_int oind) const {
    casadi_assert(oind==0, "Output index out of bounds");
    return shared_from_this();
  }

  std::vector<SXElem> SXNode::get_output(const std::vector<casadi_int>& oind) const {
    std::vector<SXElem> ret;
    ret.reserve(oind.size());
    for (casadi_int i : oind) ret.push_back(get_output(i));
    return ret;
  }

  casadi_int SXNode::eq_depth_ = 1;

  void SXNode::serialize_node(SerializingStream& s) const {
    casadi_error("'serialize_node' not defined for class " + class_name());
  }

  void SXNode::serialize(SerializingStream& s) const {
    s.pack("SXNode::op", op());
    serialize_node(s);
  }

  SXNode* SXNode::deserialize(DeserializingStream& s) {
    casadi_int op;
    s.unpack("SXNode::op", op);

    if (casadi_math<MX>::is_binary(op)) {
      return BinarySX::deserialize(s, op);
    } else if (casadi_math<MX>::is_unary(op)) {
      return UnarySX::deserialize(s, op);
    }

    auto it = SXNode::deserialize_map.find(op);
    if (it==SXNode::deserialize_map.end()) {
      casadi_error("Not implemented op " + str(casadi_int(op)));
    } else {
      return it->second(s);
    }
  }

  SXElem SXNode::shared_from_this() {
    return SXElem(this, false);
  }

  const SXElem SXNode::shared_from_this() const {
    return SXElem(const_cast<SXNode*>(this), false);
  }

  // Note: binary/unary operations are omitted here
  std::map<casadi_int, SXNode* (*)(DeserializingStream&)> SXNode::deserialize_map = {
    {OP_PARAMETER, SymbolicSX::deserialize},
    {OP_CONST, ConstantSX_deserialize},
    {OP_CALL, CallSX::deserialize},
    {-1, OutputSX::deserialize}};


} // namespace casadi
/// \endcond
