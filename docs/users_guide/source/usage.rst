.. _sec-syntax_differences:

Difference in usage from different languages
============================================


.. include:: defs.rst

General usage
-------------


Example:

.. list-table:: General usage
   :header-rows: 1

   * - Task
     - Python
     - C++
     - MATLAB/Octave
     - Julia
   * - Starting |casadi|
     - .. code-block:: python

            from casadi import *
     - .. code-block:: cpp

            #include <casadi/casadi.hpp>
            using namespace casadi;
     - .. code-block:: octave

            import casadi.*
     - .. code-block:: julia

            using CasADiNative
            # or
            import CasADiNative as ca
   * - Printing object
     - .. code-block:: python

            print(A)
     - .. code-block:: cpp

            std::cout << A;
     - .. code-block:: octave

            disp(A)
     - .. code-block:: julia

            println(A)

   * - Printing with type information
     - ``A <ENTER>`` (interactive), ``print(repr(A))``
     - .. code-block:: cpp

            std::cout << repr(A);
     - ``A <ENTER>`` (interactive), ``disp(repr(A))``
     - ``A <ENTER>`` (interactive), ``display(A)``

   * - Get (extended) representation, ``more=false`` by default
     - ``A.str(more)``
     - ``str(A, more)``
     - ``str(A, more)``
     - ``ca.str(A, more)``

   * - Calling a class function
     - .. code-block:: python

            SX.zeros(3,4)
     - .. code-block:: cpp

            SX::zeros(3,4)
     - .. code-block:: octave

            SX.zeros(3,4)
     - .. code-block:: julia

            ca.SX.zeros(3,4)

   * - Creating a dictionary (e.g. for options) 
     - .. code-block:: python

            d = dict(opt1=opt1)
            #or
            d = {'opt1':opt1}
            #or
            d = {}; a['opt1'] = opt1
     - .. code-block:: cpp

            Dict a;
            a["opt1"] = opt1;
     - .. code-block:: octave

            a = struct;
            a.opt1 = opt1;
            
            #or
            a = struct('opt1',opt1);
     - .. code-block:: julia

            d = Dict("opt1" => opt1)
            # or
            d = (opt1 = opt1,)

   * - Creating a symbol
     - .. code-block:: python

            MX.sym("x",2,2)
     - .. code-block:: cpp

            MX::sym("x",2,2)
     - .. code-block:: octave

            MX.sym('x',2,2)
     - .. code-block:: julia

            ca.MX.sym("x",2,2)

   * - Creating a function
     - .. code-block:: python

            Function("f",[x,y],[x+y])
     - .. code-block:: cpp

            Function("f",{x,y},{x+y})
     - .. code-block:: octave

            Function('f',{x,y},{x+y})
     - .. code-block:: julia

            ca.Function("f",[x,y],[x+y])


   * - Calling a function (form 1)
     - .. code-block:: python

            z=f(x,y)
     - .. code-block:: cpp

            z = f({x,y})
     - .. code-block:: octave

            z=f(x,y)
     - .. code-block:: julia

            z = f(x,y)

   * - Calling a function (form 2)
     - .. code-block:: python

            res = f(x=x,y=y)
            res["z"]
     - .. code-block:: cpp

            auto res =\
            f({{"x",x},{"y",y}});
            res["z"]
     - .. code-block:: octave

            res=f('x',x,'y',y)
            res.z
     - .. code-block:: julia

            res = f(x=x,y=y)
            res["z"]

   * - Create an NLP solver
     - .. code-block:: python

            nlp = {"x":x,"f":f}
            nlpsol("S","ipopt",nlp)
     - .. code-block:: cpp

            MXDict nlp =\
            {{"x",x},{"f",f}};
            nlpsol("S","ipopt",nlp);
     - .. code-block:: octave

            nlp=struct('x',x,'f',f);
            nlpsol('S','ipopt',nlp);
     - .. code-block:: julia

            nlp = Dict("x"=>x,"f"=>f)
            ca.nlpsol("S","ipopt",nlp)
 


.. list-table:: General usage (Java, JavaScript, C#)
   :header-rows: 1

   * - Task
     - Python
     - Java
     - JavaScript
     - C#

   * - Starting |casadi|
     - .. code-block:: python

            from casadi import *
     - .. code-block:: java

            import org.casadi.*;
     - .. code-block:: javascript

            const ca = await require("@casadi/casadi-wasm")();
     - .. code-block:: csharp

            using CasADi;

   * - Printing object
     - .. code-block:: python

            print(A)
     - .. code-block:: java

            System.out.println(A);
     - .. code-block:: javascript

            console.log(A)
     - .. code-block:: csharp

            Console.WriteLine(A);

   * - Printing with type information
     - ``A <ENTER>`` (interactive), ``print(repr(A))``
     - (currently unsupported)
     - (currently unsupported)
     - (currently unsupported)

   * - Get (extended) representation, ``more=false`` by default
     - ``A.str(more)``
     - ``A.str(more)``
     - ``A.str(more)``
     - ``A.str(more)``

   * - Calling a class function
     - .. code-block:: python

            SX.zeros(3,4)
     - .. code-block:: java

            SX.zeros(3,4)
     - .. code-block:: javascript

            ca.SX.zeros(3,4)
     - .. code-block:: csharp

            SX.zeros(3,4)

   * - Creating a dictionary (e.g. for options) 
     - .. code-block:: python

            d = dict(opt1=opt1)
            #or
            d = {'opt1':opt1}
            #or
            d = {}; a['opt1'] = opt1
     - .. code-block:: java

            Map<String, Object> d =
                Map.of("opt1", opt1);
     - .. code-block:: javascript

            d = {opt1: opt1}
     - .. code-block:: csharp

            var d =
             new Dict
             {["opt1"] = opt1};

   * - Creating a symbol
     - .. code-block:: python

            MX.sym("x",2,2)
     - .. code-block:: java

            MX.sym("x",2,2)
     - .. code-block:: javascript

            ca.MX.sym("x",2,2)
     - .. code-block:: csharp

            MX.sym("x",2,2)

   * - Creating a function
     - .. code-block:: python

            Function("f",[x,y],[x+y])
     - .. code-block:: java

            new Function("f",
              List.of(x,y),
              List.of(x.plus(y)))
     - .. code-block:: javascript

            ca.Function("f",[x,y],[ca.plus(x,y)])
     - .. code-block:: csharp

            new Function("f",
              new[] {x,y},
              new[] {x+y})

   * - Calling a function (form 1)
     - .. code-block:: python

            z=f(x,y)
     - .. code-block:: java

            z = f.invoke(x,y)
     - .. code-block:: javascript

            z = f(x,y)
     - .. code-block:: csharp

            z = f.call(x,y)[0]

   * - Calling a function (form 2)
     - .. code-block:: python

            res = f(x=x,y=y)
            res["z"]
     - .. code-block:: java

            res = f.invoke(
              Map.of("x",x,"y",y));
            res.get("z")
     - .. code-block:: javascript

            res = f({x: x, y: y})
            res.z
     - .. code-block:: csharp

            res = f.call(
              new MXDict
              {["x"] = x, ["y"] = y});
            res["z"]

   * - Create an NLP solver
     - .. code-block:: python

            nlp = {"x":x,"f":f}
            nlpsol("S","ipopt",nlp)
     - .. code-block:: java

            ca.nlpsol("S","ipopt",
              Map.of("x",x,"f",f))
     - .. code-block:: javascript

            ca.nlpsol("S","ipopt",{x: x, f: f})
     - .. code-block:: csharp

            ca.nlpsol("S","ipopt",
              new MXDict
              {["x"] = x, ["f"] = f})



List of operations
------------------

The following is a list of the most important operations. Operations that differ between the different
languages are marked with a star (*). This list is neither complete, nor does it show all the variants of
each operation. Further information is available in the API documentation.



.. list-table:: General usage
   :header-rows: 1

   * - Task
     - Python
     - C++
     - MATLAB/Octave
     - Julia
   * - Addition, subtraction
     - .. code-block:: python

            x+y, x-y, -x
     - .. code-block:: cpp

            x+y, x-y, -x
     - .. code-block:: octave

            x+y, x-y, -x
     - .. code-block:: julia

            x+y, x-y, -x
   * - Elementwise multiplication, division
     - .. code-block:: python

            x*y, x/y
     - .. code-block:: cpp

            x*y, x/y
     - .. code-block:: octave

            x.*y, x./y
     - .. code-block:: julia

            x.*y, x./y
   * -  Matrix multiplication
     - .. code-block:: python3

            x @ y
     - .. code-block:: cpp

            mtimes(x,y)
     - .. code-block:: octave

            x*y
     - .. code-block:: julia

            x*y
   * - Linear system solve
     - .. code-block:: python3

            solve(A,b)
     - .. code-block:: cpp

            solve(A,b)
     - .. code-block:: octave

            A\b
     - .. code-block:: julia

            A\b
   * - Natural exponential function and logarithm
     - .. code-block:: python

            exp(x), log(x)
     - .. code-block:: cpp

            exp(x), log(x)
     - .. code-block:: octave

            exp(x), log(x)
     - .. code-block:: julia

            exp.(x), log.(x)
   * - Exponentiation
     - .. code-block:: python

            x**y
     - .. code-block:: cpp

            pow(x,y)
     - .. code-block:: octave

            x^y, x.^y
     - .. code-block:: julia

            x^y, x.^y

   * - Square root
     - .. code-block:: python

            sqrt(x)
     - .. code-block:: cpp

            sqrt(x)
     - .. code-block:: octave

            sqrt(x)
     - .. code-block:: julia

            sqrt.(x)
   * -  Trigonometric functions
     - .. code-block:: python

            sin(x), cos(x), tan(x)
     - .. code-block:: cpp

            sin(x), cos(x), tan(x)
     - .. code-block:: octave

            sin(x), cos(x), tan(x)
     - .. code-block:: julia

            sin.(x), cos.(x), tan.(x)
   * - Inverse trigonometric
     - .. code-block:: python

            asin(x), acos(x)
     - .. code-block:: cpp

            asin(x), acos(x)
     - .. code-block:: octave

            asin(x), acos(x)
     - .. code-block:: julia

            asin.(x), acos.(x)
   * - Two argument arctangent
     - .. code-block:: python

            atan2(y, x)
     - .. code-block:: cpp

            atan2(y, x)
     - .. code-block:: octave

            atan2(y, x)
     - .. code-block:: julia

            atan.(y, x)
   * - Hyperbolic functions
     - .. code-block:: python

            sinh(x), cosh(x), tanh(x)
     - .. code-block:: cpp

            sinh(x), cosh(x), tanh(x)
     - .. code-block:: octave

            sinh(x), cosh(x), tanh(x)
     - .. code-block:: julia

            sinh.(x), cosh.(x), tanh.(x)
   * - Inverse hyperbolic
     - .. code-block:: python

            asinh(x), acosh(x)
     - .. code-block:: cpp

            asinh(x), acosh(x)
     - .. code-block:: octave

            asinh(x), acosh(x)
     - .. code-block:: julia

            asinh.(x), acosh.(x)

   * - Inequalities
     - .. code-block:: python

            a<b, a<=b, a>b, a>=b
     - .. code-block:: cpp

            a<b, a<=b, a>b, a>=b
     - .. code-block:: octave

            a<b, a<=b, a>b, a>=b
     - .. code-block:: julia

            a<b, a<=b, a>b, a>=b
   * - (*Not*) equal to
     - .. code-block:: python

            a==b, a!=b
     - .. code-block:: cpp

            a==b, a!=b
     - .. code-block:: octave

            a==b, a~=b
     - .. code-block:: julia

            a==b, a!=b
   * - Logical and
     - .. code-block:: python

            logic_and(a, b)
     - .. code-block:: cpp

            a && b
     - .. code-block:: octave

            a & b
     - .. code-block:: julia

            a .& b
   * - Logical or
     - .. code-block:: python

            logic_or(a, b)
     - .. code-block:: cpp

            a || b
     - .. code-block:: octave

            a | b
     - .. code-block:: julia

            a .| b
   * - Logical not
     - .. code-block:: python

            logic_not(a)
     - .. code-block:: cpp

            !a
     - .. code-block:: octave

            ~a
     - .. code-block:: julia

            .!a
   * - Round to integer
     - .. code-block:: python

            floor(x), ceil(x)
     - .. code-block:: cpp

            floor(x), ceil(x)
     - .. code-block:: octave

            floor(x), ceil(x)
     - .. code-block:: julia

            floor.(x), ceil.(x)
   * - Modulus after division
     - .. code-block:: python

            fmod(x, y), remainder(x,y)
     - .. code-block:: cpp

            fmod(x, y), remainder(x,y)
     - .. code-block:: octave

            rem(x, y), remainder(x,y)
     - .. code-block:: julia

            rem.(x, y), ca.remainder(x,y)
   * - Absolute value
     - .. code-block:: python

            fabs(x)
     - .. code-block:: cpp

            fabs(x)
     - .. code-block:: octave

            abs(x)
     - .. code-block:: julia

            abs.(x)
   * - Norm
     - .. code-block:: python

            norm_1(x)
     - .. code-block:: cpp

            norm_1(x)
     - .. code-block:: octave

            norm(x,1)
     - .. code-block:: julia

            ca.norm(x,1)
   * - Sign function
     - .. code-block:: python

            sign(x)
     - .. code-block:: cpp

            sign(x)
     - .. code-block:: octave

            sign(x)
     - .. code-block:: julia

            sign.(x)
   * - (Inverse) error function
     - .. code-block:: python

            erf(x), erfinv(x)
     - .. code-block:: cpp

            erf(x), erfinv(x)
     - .. code-block:: octave

            erf(x), erfinv(x)
     - .. code-block:: julia

            ca.erf(x), ca.erfinv(x)
   * - Elementwise min and max
     - .. code-block:: python

            fmin(x, y), fmax(x, y)
     - .. code-block:: cpp

            fmin(x, y), fmax(x, y)
     - .. code-block:: octave

            min(x, y), max(x, y)
     - .. code-block:: julia

            min.(x, y), max.(x, y)
   * - Global min and max
     - .. code-block:: python

            mmin(x), mmax(x)
     - .. code-block:: cpp

            mmin(x), mmax(x)
     - .. code-block:: octave

            mmin(x), mmax(x)
     - .. code-block:: julia

            minimum(x), maximum(x)
   * - Index of first nonzero
     - .. code-block:: python

            find(x)
     - .. code-block:: cpp

            find(x)
     - .. code-block:: octave

            find(x)
     - .. code-block:: julia

            ca.find(x)
   * -  If-then-else
     - .. code-block:: python

            if_else(c, x, y)
     - .. code-block:: cpp

            if_else(c, x, y)
     - .. code-block:: octave

            if_else(c, x, y)
     - .. code-block:: julia

            ifelse(c, x, y)
   * - Transpose
     - .. code-block:: python

            A.T
     - .. code-block:: cpp

            A.T()
     - .. code-block:: octave

            A',A.'
     - .. code-block:: julia

            A', transpose(A)
   * - Inner product
     - .. code-block:: python

            dot(x, y)
     - .. code-block:: cpp

            dot(x, y)
     - .. code-block:: octave

            dot(x, y)
     - .. code-block:: julia

            ca.dot(x, y)
   * - Horizontal/vertical concatenation
     - .. code-block:: python

            horzcat(x, y)
            vertcat(x, y)
            hcat([x, y])
            vcat([x, y])
     - .. code-block:: cpp

            horzcat(x, y)
            vertcat(x, y)
            MX::horzcat({x,y})
            MX::vertcat({x,y})
     - .. code-block:: octave

            [x,y]
            [x; y]
            c = {x,y};
            [c{:}]
            vertcat(c{:})
     - .. code-block:: julia

            [x y]
            [x; y]
            c = [x, y]
            hcat(c...)
            vcat(c...)
   * - Horizontal/vertical split (inverse of concatenation)
     - .. code-block:: python

            vertsplit(x)
            horzsplit(x)
     - .. code-block:: cpp

            vertsplit(x)
            horzsplit(x)
     - .. code-block:: octave

            vertsplit(x)
            horzsplit(x)
     - .. code-block:: julia

            ca.vertsplit(x)
            ca.horzsplit(x)
   * - Element access
     - .. code-block:: python

            # 0-based
            A[i,j]
            A[i]
     - .. code-block:: cpp

            // 0-based
            A(i,j)
            A(i)
     - .. code-block:: octave

            %  1-based
            A(i,j)
            A(i)
     - .. code-block:: julia

            #  1-based
            A[i,j]
            A[i]

   * - Element assignment
     - .. code-block:: python

            # 0-based
            A[i,j] = b
            A[i] = b
     - .. code-block:: cpp

            // 0-based
            A(i,j) = b
            A(i) = b
     - .. code-block:: octave

            %  1-based
            A(i,j) = b
            A(i) = b
     - .. code-block:: julia

            #  1-based
            A[i,j] = b
            A[i] = b
   * - Nonzero access
     - .. code-block:: python

            # 0-based
            A.nz[k]
     - .. code-block:: cpp

            // 0-based
            A.nz(k)
     - .. code-block:: octave

            (currently unsupported)
     - .. code-block:: julia

            #  1-based
            A.nz[k]
   * - Nonzero assignment
     - .. code-block:: python

            # 0-based
            A.nz[k] = b
     - .. code-block:: cpp

            // 0-based
            A.nz(k) = b
     - .. code-block:: octave

            (currently unsupported)
     - .. code-block:: julia

            #  1-based
            A.nz[k] = b
   * - Project to a different sparsity
     - .. code-block:: python

            project(x, s)
     - .. code-block:: cpp

            project(x, s)
     - .. code-block:: octave

            project(x, s)
     - .. code-block:: julia

            ca.project(x, s)


.. list-table:: General usage (Java, JavaScript, C#)
   :header-rows: 1

   * - Task
     - Python
     - Java
     - JavaScript
     - C#

   * - Addition, subtraction
     - .. code-block:: python

            x+y, x-y, -x
     - .. code-block:: java

            x.plus(y), x.minus(y)
            x.unaryMinus()
     - .. code-block:: javascript

            ca.plus(x, y), ca.minus(x, y)
            x.uminus()
     - .. code-block:: csharp

            x+y, x-y, -x

   * - Elementwise multiplication, division
     - .. code-block:: python

            x*y, x/y
     - .. code-block:: java

            x.times(y), x.div(y)
     - .. code-block:: javascript

            ca.times(x, y), ca.rdivide(x, y)
     - .. code-block:: csharp

            x*y, x/y

   * -  Matrix multiplication
     - .. code-block:: python3

            x @ y
     - .. code-block:: java

            ca.mtimes(x, y)
     - .. code-block:: javascript

            ca.mtimes(x, y)
     - .. code-block:: csharp

            ca.mtimes(x, y)

   * - Linear system solve
     - .. code-block:: python3

            solve(A,b)
     - .. code-block:: java

            ca.solve(A, b)
     - .. code-block:: javascript

            ca.solve(A, b)
     - .. code-block:: csharp

            ca.solve(A, b)

   * - Natural exponential function and logarithm
     - .. code-block:: python

            exp(x), log(x)
     - .. code-block:: java

            ca.exp(x), ca.log(x)
     - .. code-block:: javascript

            ca.exp(x), ca.log(x)
     - .. code-block:: csharp

            ca.exp(x), ca.log(x)

   * - Exponentiation
     - .. code-block:: python

            x**y
     - .. code-block:: java

            ca.power(x, y)
     - .. code-block:: javascript

            ca.power(x, y)
     - .. code-block:: csharp

            ca.power(x, y)

   * - Square root
     - .. code-block:: python

            sqrt(x)
     - .. code-block:: java

            ca.sqrt(x)
     - .. code-block:: javascript

            ca.sqrt(x)
     - .. code-block:: csharp

            ca.sqrt(x)

   * -  Trigonometric functions
     - .. code-block:: python

            sin(x), cos(x), tan(x)
     - .. code-block:: java

            ca.sin(x), ca.cos(x), ca.tan(x)
     - .. code-block:: javascript

            ca.sin(x), ca.cos(x), ca.tan(x)
     - .. code-block:: csharp

            ca.sin(x), ca.cos(x), ca.tan(x)

   * - Inverse trigonometric
     - .. code-block:: python

            asin(x), acos(x)
     - .. code-block:: java

            ca.asin(x), ca.acos(x)
     - .. code-block:: javascript

            ca.asin(x), ca.acos(x)
     - .. code-block:: csharp

            ca.asin(x), ca.acos(x)

   * - Two argument arctangent
     - .. code-block:: python

            atan2(y, x)
     - .. code-block:: java

            ca.atan2(y, x)
     - .. code-block:: javascript

            ca.atan2(y, x)
     - .. code-block:: csharp

            ca.atan2(y, x)

   * - Hyperbolic functions
     - .. code-block:: python

            sinh(x), cosh(x), tanh(x)
     - .. code-block:: java

            ca.sinh(x), ca.cosh(x), ca.tanh(x)
     - .. code-block:: javascript

            ca.sinh(x), ca.cosh(x), ca.tanh(x)
     - .. code-block:: csharp

            ca.sinh(x), ca.cosh(x), ca.tanh(x)

   * - Inverse hyperbolic
     - .. code-block:: python

            asinh(x), acosh(x)
     - .. code-block:: java

            ca.asinh(x), ca.acosh(x)
     - .. code-block:: javascript

            ca.asinh(x), ca.acosh(x)
     - .. code-block:: csharp

            ca.asinh(x), ca.acosh(x)

   * - Inequalities
     - .. code-block:: python

            a<b, a<=b, a>b, a>=b
     - .. code-block:: java

            ca.lt(a, b), ca.le(a, b)
            ca.gt(a, b), ca.ge(a, b)
     - .. code-block:: javascript

            ca.lt(a, b), ca.le(a, b)
            ca.gt(a, b), ca.ge(a, b)
     - .. code-block:: csharp

            a<b, a<=b, a>b, a>=b

   * - (*Not*) equal to
     - .. code-block:: python

            a==b, a!=b
     - .. code-block:: java

            ca.eq(a, b), ca.ne(a, b)
     - .. code-block:: javascript

            ca.eq(a, b), ca.ne(a, b)
     - .. code-block:: csharp

            a==b, a!=b

   * - Logical and
     - .. code-block:: python

            logic_and(a, b)
     - .. code-block:: java

            ca.logic_and(a, b)
     - .. code-block:: javascript

            ca.logic_and(a, b)
     - .. code-block:: csharp

            ca.logic_and(a, b)

   * - Logical or
     - .. code-block:: python

            logic_or(a, b)
     - .. code-block:: java

            ca.logic_or(a, b)
     - .. code-block:: javascript

            ca.logic_or(a, b)
     - .. code-block:: csharp

            ca.logic_or(a, b)

   * - Logical not
     - .. code-block:: python

            logic_not(a)
     - .. code-block:: java

            ca.logic_not(a)
     - .. code-block:: javascript

            ca.logic_not(a)
     - .. code-block:: csharp

            ca.logic_not(a)

   * - Round to integer
     - .. code-block:: python

            floor(x), ceil(x)
     - .. code-block:: java

            ca.floor(x), ca.ceil(x)
     - .. code-block:: javascript

            ca.floor(x), ca.ceil(x)
     - .. code-block:: csharp

            ca.floor(x), ca.ceil(x)

   * - Modulus after division
     - .. code-block:: python

            fmod(x, y), remainder(x,y)
     - .. code-block:: java

            ca.fmod(x, y), ca.IEEEremainder(x,y)
     - .. code-block:: javascript

            ca.fmod(x, y), ca.remainder(x,y)
     - .. code-block:: csharp

            ca.fmod(x, y), ca.IEEERemainder(x,y)

   * - Absolute value
     - .. code-block:: python

            fabs(x)
     - .. code-block:: java

            ca.abs(x)
     - .. code-block:: javascript

            ca.fabs(x)
     - .. code-block:: csharp

            ca.fabs(x)

   * - Norm
     - .. code-block:: python

            norm_1(x)
     - .. code-block:: java

            ca.norm_1(x)
     - .. code-block:: javascript

            ca.norm_1(x)
     - .. code-block:: csharp

            ca.norm_1(x)

   * - Sign function
     - .. code-block:: python

            sign(x)
     - .. code-block:: java

            ca.sign(x)
     - .. code-block:: javascript

            ca.sign(x)
     - .. code-block:: csharp

            ca.sign(x)

   * - (Inverse) error function
     - .. code-block:: python

            erf(x), erfinv(x)
     - .. code-block:: java

            ca.erf(x), ca.erfinv(x)
     - .. code-block:: javascript

            ca.erf(x), ca.erfinv(x)
     - .. code-block:: csharp

            ca.erf(x), ca.erfinv(x)

   * - Elementwise min and max
     - .. code-block:: python

            fmin(x, y), fmax(x, y)
     - .. code-block:: java

            ca.fmin(x, y), ca.fmax(x, y)
     - .. code-block:: javascript

            ca.fmin(x, y), ca.fmax(x, y)
     - .. code-block:: csharp

            ca.fmin(x, y), ca.fmax(x, y)

   * - Global min and max
     - .. code-block:: python

            mmin(x), mmax(x)
     - .. code-block:: java

            ca.mmin(x), ca.mmax(x)
     - .. code-block:: javascript

            ca.mmin(x), ca.mmax(x)
     - .. code-block:: csharp

            ca.mmin(x), ca.mmax(x)

   * - Index of first nonzero
     - .. code-block:: python

            find(x)
     - .. code-block:: java

            ca.find(x)
     - .. code-block:: javascript

            ca.find(x)
     - .. code-block:: csharp

            ca.find(x)

   * -  If-then-else
     - .. code-block:: python

            if_else(c, x, y)
     - .. code-block:: java

            ca.if_else(c, x, y)
     - .. code-block:: javascript

            ca.if_else(c, x, y)
     - .. code-block:: csharp

            ca.if_else(c, x, y)

   * - Transpose
     - .. code-block:: python

            A.T
     - .. code-block:: java

            A.T()
     - .. code-block:: javascript

            A.T
     - .. code-block:: csharp

            A.T

   * - Inner product
     - .. code-block:: python

            dot(x, y)
     - .. code-block:: java

            ca.dot(x, y)
     - .. code-block:: javascript

            ca.dot(x, y)
     - .. code-block:: csharp

            ca.dot(x, y)

   * - Horizontal/vertical concatenation
     - .. code-block:: python

            horzcat(x, y)
            vertcat(x, y)
            hcat([x, y])
            vcat([x, y])
     - .. code-block:: java

            ca.horzcat(x, y)
            ca.vertcat(x, y)
            ca.hcat(List.of(x, y))
            ca.vcat(List.of(x, y))
     - .. code-block:: javascript

            ca.horzcat(x, y)
            ca.vertcat(x, y)
            ca.hcat([x, y])
            ca.vcat([x, y])
     - .. code-block:: csharp

            ca.horzcat(x, y)
            ca.vertcat(x, y)
            ca.hcat(new[] {x, y})
            ca.vcat(new[] {x, y})

   * - Horizontal/vertical split (inverse of concatenation)
     - .. code-block:: python

            vertsplit(x)
            horzsplit(x)
     - .. code-block:: java

            ca.vertsplit(x)
            ca.horzsplit(x)
     - .. code-block:: javascript

            ca.vertsplit(x)
            ca.horzsplit(x)
     - .. code-block:: csharp

            ca.vertsplit(x)
            ca.horzsplit(x)

   * - Element access
     - .. code-block:: python

            # 0-based
            A[i,j]
            A[i]
     - .. code-block:: java

            // 0-based
            A.get(i,j)
            A.get(i)
     - .. code-block:: javascript

            // 0-based
            A.get(i, j)
            A[i]
     - .. code-block:: csharp

            // 0-based
            A[i,j]
            A[i]

   * - Element assignment
     - .. code-block:: python

            # 0-based
            A[i,j] = b
            A[i] = b
     - .. code-block:: java

            // 0-based
            A.set(i, j, b)
            A.set(i, b)
     - .. code-block:: javascript

            // 0-based
            A.set(i, j, b)
            A[i] = b
     - .. code-block:: csharp

            // 0-based
            A[i,j] = b
            A[i] = b

   * - Nonzero access
     - .. code-block:: python

            # 0-based
            A.nz[k]
     - .. code-block:: java

            // 0-based
            A.get_nz(k)
     - .. code-block:: javascript

            // 0-based
            A.nz[k]
     - .. code-block:: csharp

            // 0-based
            A.nz[k]

   * - Nonzero assignment
     - .. code-block:: python

            # 0-based
            A.nz[k] = b
     - .. code-block:: java

            // 0-based
            A.set_nz(k, b)
     - .. code-block:: javascript

            // 0-based
            A.nz[k] = b
     - .. code-block:: csharp

            // 0-based
            A.nz[k] = b

   * - Project to a different sparsity
     - .. code-block:: python

            project(x, s)
     - .. code-block:: java

            ca.project(x, s)
     - .. code-block:: javascript

            ca.project(x, s)
     - .. code-block:: csharp

            ca.project(x, s)


