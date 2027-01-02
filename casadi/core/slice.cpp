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


#include "slice.hpp"
#include "casadi_misc.hpp"
#include "serializing_stream.hpp"

namespace casadi {

  Slice::Slice() : start(0), stop(std::numeric_limits<casadi_int>::max()), step(1) {
  }

  Slice::Slice(casadi_int i, bool ind1) : start(i-ind1), stop(i-ind1), step(1) {
    casadi_assert(!(ind1 && i<=0),
                          "Matlab is 1-based, but requested index " +
                          str(i) +  ". Note that negative slices are"
                          " disabled in the Matlab interface. "
                          "Possibly you may want to use 'end'.");
    // stop must not reach the end marker
    casadi_assert(start < std::numeric_limits<casadi_int>::max()-1,
                  "Index " + str(i) + " out of bounds");
    stop++;
    if (i==-1) stop = std::numeric_limits<casadi_int>::max();
  }

  Slice::Slice(casadi_int start, casadi_int stop, casadi_int step) :
    start(start), stop(stop), step(step) {
    casadi_assert(step!=0, "Slice step must be non-zero.");
  }

  Slice::Slice(int start, int stop, int step)
    : Slice(static_cast<casadi_int>(start), static_cast<casadi_int>(stop),
            static_cast<casadi_int>(step)) {
  }
  Slice::Slice(int start, casadi_int stop, int step)
    : Slice(static_cast<casadi_int>(start), stop, static_cast<casadi_int>(step)) {
  }
  Slice::Slice(casadi_int start, int stop, int step)
    : Slice(start, static_cast<casadi_int>(stop), static_cast<casadi_int>(step)) {
  }

  Slice Slice::operator-(casadi_int i) const {
    return Slice(start==std::numeric_limits<casadi_int>::min() ? start : start-i,
                 stop==std::numeric_limits<casadi_int>::max() ? stop : stop-i,
                 step);
  }

  Slice Slice::operator*(casadi_int i) const {
    return Slice(start==std::numeric_limits<casadi_int>::min() ? start : start*i,
                 stop==std::numeric_limits<casadi_int>::max() ? stop : stop*i,
                 step*i);
  }

  Slice Slice::apply(casadi_int len, bool ind1) const {
    casadi_assert(step!=0, "Slice step must be non-zero.");
    casadi_int start = this->start;
    if (start==std::numeric_limits<casadi_int>::min()) {
      start = (step < 0) ? len - 1 : 0;
    } else if (start<0) {
      start+=len;
    }
    casadi_int stop = this->stop;
    if (stop==std::numeric_limits<casadi_int>::max()) {
      stop = (step < 0) ? -1 : len;
    } else if (stop<0) {
      stop+=len;
    }

    casadi_assert(stop<=len,
      "Slice (start=" + str(start) + ", stop=" + str(stop) + ", step=" + str(step)
      + ") out of bounds with supplied length of " + str(len));
    casadi_assert(start>=0 || (len==0 && step<0),
      "Slice (start=" + str(start) + ", stop=" + str(stop) + ", step=" + str(step)
      + ") out of bounds with start<0.");
    casadi_assert(step>0 || stop>=-1,
      "Slice (start=" + str(start) + ", stop=" + str(stop) + ", step=" + str(step)
      + ") out of bounds with stop<-1.");

    return Slice(start+ind1, stop+ind1, step);
  }

  std::vector<casadi_int> Slice::all() const {
    casadi_assert(step!=0, "Slice step must be non-zero.");
    casadi_assert(start!=std::numeric_limits<casadi_int>::min(), "Need a length");
    casadi_assert(stop!=std::numeric_limits<casadi_int>::max(), "Need a length");

    if ((stop>=start && step<0) ||
        (stop<=start && step>0)) return std::vector<casadi_int>();

    return range(start, stop, step);
  }

  std::vector<casadi_int> Slice::all(casadi_int len, bool ind1) const {
    return apply(len, ind1).all();
  }

  size_t Slice::size() const {
    casadi_assert(start!=std::numeric_limits<casadi_int>::min() &&
                  stop!=std::numeric_limits<casadi_int>::max(),
                  "Cannot determine numel of slice.");
    return all(std::numeric_limits<casadi_int>::max()).size();
  }

  bool Slice::is_empty() const {
    return size()==0;
  }

  void Slice::disp(std::ostream& stream, bool more) const {
    bool from_beginning = start == 0;
    bool till_end = stop == std::numeric_limits<casadi_int>::max();
    bool skip_none = step==1;
    if (stop==start+1) {
      stream << start;
    } else {
      if (!from_beginning) stream << start;
      stream << ":";
      if (!till_end) stream << stop;
      if (!skip_none) stream << ":" << step;
    }
  }

  std::vector<casadi_int> Slice::all(const Slice& outer, casadi_int len) const {
    casadi_assert(step!=0, "Slice step must be non-zero.");
    casadi_assert(outer.step!=0, "Outer slice step must be non-zero.");

    casadi_int o_start = outer.start;
    if (o_start==std::numeric_limits<casadi_int>::min()) {
      o_start = (outer.step < 0) ? len - 1 : 0;
    } else if (o_start<0) {
      o_start += len;
    }
    casadi_int o_stop = outer.stop;
    if (o_stop==std::numeric_limits<casadi_int>::max()) {
      o_stop = (outer.step < 0) ? -1 : len;
    } else if (o_stop<0) {
      o_stop += len;
    }
    casadi_assert(o_stop<=len,
      "Slice (start=" + str(o_start) + ", stop=" + str(o_stop) + ", step=" + str(outer.step)
      + ") out of bounds with supplied length of " + str(len));
    casadi_assert(o_start>=0,
      "Slice (start=" + str(o_start) + ", stop=" + str(o_stop) + ", step=" + str(outer.step)
      + ") out of bounds with start<0.");
    casadi_assert(outer.step>0 || o_stop>=-1,
      "Slice (start=" + str(o_start) + ", stop=" + str(o_stop) + ", step=" + str(outer.step)
      + ") out of bounds with stop<-1.");

    casadi_int i_start = start;
    if (i_start==std::numeric_limits<casadi_int>::min()) {
      i_start = (step < 0) ? len - 1 : 0;
    } else if (i_start<0) {
      i_start += len;
    }
    casadi_int i_stop = stop;
    if (i_stop==std::numeric_limits<casadi_int>::max()) {
      i_stop = (step < 0) ? -1 : len;
    } else if (i_stop<0) {
      i_stop += len;
    }
    casadi_assert(i_start>=0,
      "Slice (start=" + str(i_start) + ", stop=" + str(i_stop) + ", step=" + str(step)
      + ") out of bounds with start<0.");
    casadi_assert(step>0 || i_stop>=-1,
      "Slice (start=" + str(i_start) + ", stop=" + str(i_stop) + ", step=" + str(step)
      + ") out of bounds with stop<-1.");

    if ((o_stop>=o_start && outer.step<0) ||
        (o_stop<=o_start && outer.step>0)) return std::vector<casadi_int>();
    if ((i_stop>=i_start && step<0) ||
        (i_stop<=i_start && step>0)) return std::vector<casadi_int>();

    casadi_int o_diff = o_stop - o_start;
    casadi_int n_outer = o_diff / outer.step + (o_diff % outer.step != 0);
    casadi_int i_diff = i_stop - i_start;
    casadi_int n_inner = i_diff / step + (i_diff % step != 0);

    std::vector<casadi_int> ret;
    ret.reserve(static_cast<size_t>(n_outer) * static_cast<size_t>(n_inner));
    casadi_int base = o_start;
    for (casadi_int ko=0; ko<n_outer; ++ko) {
      casadi_int j = base + i_start;
      for (casadi_int ki=0; ki<n_inner; ++ki) {
        ret.push_back(j);
        j += step;
      }
      base += outer.step;
    }
    return ret;
  }

  bool Slice::is_scalar(casadi_int len) const {
    casadi_assert(step!=0, "Slice step must be non-zero.");
    casadi_int start = this->start, stop = this->stop;
    if (start==std::numeric_limits<casadi_int>::min()) {
      start = (step < 0) ? len - 1 : 0;
    } else if (start<0) {
      start+=len;
    }
    if (stop==std::numeric_limits<casadi_int>::max()) {
      stop = (step < 0) ? -1 : len;
    } else if (stop<0) {
      stop+=len;
    }
    start = std::min(start, len);
    stop = std::min(stop, len);
    if ((stop>start) != (step>0)) return false;
    casadi_int nret = (stop-start)/step + ((stop-start)%step!=0);
    return nret==1;
  }

  casadi_int Slice::scalar(casadi_int len) const {
    casadi_assert_dev(is_scalar(len));
    casadi_int start = this->start==std::numeric_limits<casadi_int>::min() ?
      ((step < 0) ? len - 1 : 0) : this->start;
    casadi_assert(start >= -len && start < len, "Slice::getScalar: out of bounds");
    return start >= 0 ? start : start+len;
  }

  Slice CASADI_EXPORT to_slice(const std::vector<casadi_int>& v, bool ind1) {
    Slice r;
    casadi_assert(is_slice(v, ind1), "Cannot be represented as a Slice");
    if (v.empty()) {
      r.start=r.stop=0;
      r.step = 1;
    } else if (v.size()==1) {
      r.start = v.front()-ind1;
      casadi_assert(r.start < std::numeric_limits<casadi_int>::max()-1,
                    "Index " + str(v.front()) + " out of bounds");
      r.stop = r.start + 1;
      r.step = 1;
    } else {
      r.start = v[0]-ind1;
      r.step = v[1]-v[0];
      r.stop = r.start + r.step*v.size();
    }
    return r;
  }

  bool CASADI_EXPORT is_slice(const std::vector<casadi_int>& v, bool ind1) {
    // Always false if negative numbers or non-increasing
    casadi_int last_v = -1;
    for (casadi_int i=0; i<v.size(); ++i) {
      casadi_assert(!(ind1 && v[i]<=0),
        "Matlab is 1-based, but requested index " + str(v[i]) + ". "
        "Note that negative slices are disabled in the Matlab interface. "
        "Possibly you may want to use 'end'.");
      if (v[i]-ind1<=last_v) return false;
      last_v = v[i]-ind1;
    }

    // Always true if less than 2 elements
    if (v.size()<2) return true;

    // If two elements, true if they are different
    if (v.size()==2) return v[0]!=v[1];

    // We can now get the beginning, end and step
    casadi_int start = v[0]-ind1;
    casadi_int step = v[1]-v[0];
    //casadi_int stop = start + step*v.size();

    // Consistency check
    for (casadi_int i=2; i<v.size(); ++i) {
      if (v[i]-ind1!=start+i*step) return false;
    }

    // True if reached this point
    return true;
  }

  bool CASADI_EXPORT is_slice2(const std::vector<casadi_int>& v) {
    // Always true if 1D slice
    if (is_slice(v)) return true;

    // Always false if negative numbers or non-increasing
    casadi_int last_v = -1;
    for (casadi_int i=0; i<v.size(); ++i) {
      if (v[i]<=last_v) return false;
      last_v = v[i];
    }

    // Get the slices
    casadi_int start_outer = 0;
    casadi_int step_outer = -1;
    casadi_int start_inner = v.front();
    casadi_int step_inner = v[1]-v[0];
    casadi_int stop_inner = -1;
    for (casadi_int i=2; i<v.size(); ++i) {
      casadi_int predicted_v = start_inner+i*step_inner;
      if (v[i]!=predicted_v) {
        stop_inner = predicted_v;
        step_outer = v[i] - start_inner;
        break;
      }
    }
    casadi_assert_dev(stop_inner>=0);

    // Get the end of the outer slice
    // Calculate based on actual number of groups in the data
    casadi_int inner_size = (stop_inner - start_inner) / step_inner;
    casadi_int num_groups = v.size() / inner_size;
    casadi_int stop_outer = start_outer + num_groups * step_outer;

    // Check consistency
    std::vector<casadi_int>::const_iterator it=v.begin();
    for (casadi_int i=start_outer; i!=stop_outer; i+=step_outer) {
      for (casadi_int j=i+start_inner; j!=i+stop_inner; j+=step_inner) {
        // False if we've reached the end
        if (it==v.end()) return false;

        // Check if value matches
        if (*it++ != j) return false;
      }
    }

    // False if there are still elements not accounted for
    if (it!=v.end()) return false; // NOLINT

    // True if reached this point
    return true;
  }

  std::pair<Slice, Slice> CASADI_EXPORT to_slice2(const std::vector<casadi_int>& v) {
    casadi_assert(is_slice2(v), "Cannot be represented as a nested Slice");
    Slice inner, outer;

    // If simple slice
    if (is_slice(v)) {
      inner = to_slice(v);
      outer.start = 0;
      outer.step = outer.stop = inner.stop;
      return std::make_pair(inner, outer);
    }

    // Get the slices
    outer.start = 0;
    outer.step = -1;
    inner.start = v.front();
    inner.step = v[1]-v[0];
    inner.stop = -1;
    for (casadi_int i=2; i<v.size(); ++i) {
      casadi_int predicted_v = inner.start+i*inner.step;
      if (v[i]!=predicted_v) {
        inner.stop = predicted_v;
        outer.step = v[i] - inner.start;
        break;
      }
    }

    // Get the end of the outer slice
    // Calculate based on actual number of groups in the data
    casadi_int inner_size = (inner.stop - inner.start) / inner.step;
    casadi_int num_groups = v.size() / inner_size;
    outer.stop = outer.start + num_groups * outer.step;
    return std::make_pair(inner, outer);
  }


  void Slice::serialize(SerializingStream& s) const {
    s.pack("Slice::start", start);
    s.pack("Slice::stop", stop);
    s.pack("Slice::step", step);
  }

  Slice Slice::deserialize(DeserializingStream& s) {
    casadi_int start, stop, step;
    s.unpack("Slice::start", start);
    s.unpack("Slice::stop", stop);
    s.unpack("Slice::step", step);
    return Slice(start, stop, step);
  }

} // namespace casadi
