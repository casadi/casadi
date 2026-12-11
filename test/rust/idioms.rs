use casadi::*;

#[test]
fn operators() {
    let x = SX::sym("x");
    let a = DM::new(vec![1.0, 2.0]);
    let e = -(&a + &x) * 2.0 - &x / 3.0;
    assert_eq!(e.str(), "@1=(x/3), [((2.*(-(1+x)))-@1), ((2.*(-(2+x)))-@1)]");
    let mut b = &a * &a;
    b += 1.0;
    assert_eq!(b.nonzeros(), vec![2.0, 5.0]);
    let m = MX::sym("m");
    let y: MX = 1.0 + &m * &m;
    assert_eq!(format!("{}", y), "(1+sq(m))");
    let p = mtimes(&DM::new(vec![vec![1.0, 2.0]]), &DM::new(vec![3.0, 4.0]));
    assert_eq!(p.nonzeros(), vec![11.0]);
    // integer literals, as 2*x in Python
    assert_eq!((2 * &x - &x / 3 + 1).str(), (2.0 * &x - &x / 3.0 + 1.0).str());
    let mut n = DM::new(1.0);
    n *= 4;
    assert_eq!((n % 3).nonzeros(), vec![1.0]);
    // % as Rust's on f64: the sign of the dividend, as fmod
    let r = DM::new(vec![5.0, -5.0, 5.0, -5.0]) % DM::new(vec![3.0, 3.0, -3.0, -3.0]);
    assert_eq!(r.nonzeros(), vec![5.0 % 3.0, -5.0 % 3.0, 5.0 % -3.0, -5.0 % -3.0]);
    assert_eq!((&x % 2.0).str(), fmod(&x, 2.0).str());
    let mut m = MX::sym("m");
    m %= 2.0;
    assert_eq!(m.str(), fmod(&MX::sym("m"), 2.0).str());
    assert!(Sparsity::lower(2) == Sparsity::lower(2).T().T() && Sparsity::lower(2) != Sparsity::upper(2));
}

#[test]
fn eval_positional() {
    let x = MX::sym("x");
    let y = MX::sym("y");
    let f = Function::new("f", vec![&x, &y], vec![&x + &y, &x * &y]);
    let (s, p): (DM, DM) = f.eval((2.0, 3.0));
    assert_eq!((s.nonzeros(), p.nonzeros()), (vec![5.0], vec![6.0]));
    let (s, _): (MX, MX) = f.eval([&x, &x]);
    assert_eq!(s.str(), "f(x, x){0}");
    let g = Function::new("g", vec![&x], vec![sin(&x)]);
    let r: DM = g.eval([0.0]);
    assert_eq!(r.nonzeros(), vec![0.0]);
    let z = SX::sym("z");
    let h = Function::new("h", vec![&z], vec![&z * 2.0]);
    let r: SX = h.eval((DM::new(1.0) + &z,));
    assert_eq!(r.str(), "(2.*(1+z))");
    let all: Vec<DM> = f.eval([1.0, 1.0]);
    assert_eq!(all.len(), 2);
}

#[test]
#[should_panic(expected = "Function has 2 outputs")]
fn eval_wrong_output_count() {
    let x = MX::sym("x");
    let f = Function::new("f", vec![&x], vec![&x, &x]);
    let _: DM = f.eval([1.0]);
}

#[test]
fn function_is_send_sync() {
    fn check<T: Send + Sync>() {}
    check::<Function>();
    let x = SX::sym("x");
    let f = Function::new("f", vec![&x], vec![&x * &x]);
    let t = std::thread::spawn(move || {
        let r: DM = f.eval([3.0]);
        r.nonzeros()[0]
    });
    assert_eq!(t.join().unwrap(), 9.0);
}

#[test]
fn indexing() {
    let mut a = DM::new(vec![vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0]]);
    assert_eq!(a.at((1, 2)).nonzeros(), vec![6.0]);
    assert_eq!(a.at((.., 0)).nonzeros(), vec![1.0, 4.0]);
    assert_eq!(a.at((0, 1..)).nonzeros(), vec![2.0, 3.0]);
    assert_eq!(a.at(-1).nonzeros(), vec![6.0]);
    assert_eq!(a.at(vec![0, 3]).nonzeros(), vec![1.0, 5.0]);
    assert_eq!(a.nz(1..=2).nonzeros(), vec![4.0, 2.0]);
    a.set_at((0, ..), 0.0);
    assert_eq!(a.nonzeros(), vec![0.0, 4.0, 0.0, 5.0, 0.0, 6.0]);
    let mut x = MX::sym_vec("x", 3);
    assert_eq!(x.at(..2).str(), "x[:2]");
    x.set_nz_at(0, 1.0);
    let s = SX::sym_vec("s", 4);
    assert_eq!(s.at(1).str(), "s_1");
    let mut z = MX::new_with(2, 3);
    z.set_at((1, 2), MX::sym("y"));
    assert_eq!(z.sparsity().get_triplet(), (vec![1], vec![2]));
    // a pattern or a symbolic index, as Python's x[sp] and v[k]
    let xx = MX::sym_mat("X", 3, 3);
    assert_eq!(xx.at(Sparsity::lower(3)).str(), "project(X)");
    let k = MX::sym("k");
    let v = MX::sym_vec("v", 4);
    assert_eq!(v.at(&k).str(), "v[k]");
    let f = Function::new("f", vec![&v, &k], vec![v.at(&k)]);
    let r: f64 = f.eval((vec![10.0, 20.0, 30.0, 40.0], 1.7));
    assert_eq!(r, 20.0);
    let mut d = DM::new(vec![vec![1.0, 2.0], vec![3.0, 4.0]]);
    d.set_at(Sparsity::lower(2), 0.0);
    assert_eq!(d.nonzeros(), vec![0.0, 0.0, 2.0, 0.0]);
}

#[test]
fn gap_fixes() {
    // enum values are constants
    assert!(OP_CONST > 0 && OP_ADD != OP_SUB);
    let x = MX::sym("x");
    let p = MX::sym("p");
    let f = Function::named("f", vec![&x, &p], vec![&x * &p], vec!["x", "p"], vec!["y"]);
    // keyword call, symbolic: numbers are promoted to MX
    let r: std::collections::HashMap<String, MX> = f.eval(dict! {"x" => &x, "p" => 2.0});
    assert_eq!(r["y"].str(), "f(x, 2){0}");
    // keyword call, numeric
    let r: std::collections::HashMap<String, DM> = f.eval(dict! {"x" => 3.0, "p" => 2.0});
    assert_eq!(r["y"].nonzeros(), vec![6.0]);
    // scalar result, slice arguments
    let a = vec![DM::new(3.0), DM::new(4.0)];
    let y: f64 = f.eval(&a);
    assert_eq!(y, 12.0);
    // float literals infer without f32
    let t = linspace(0.0, 1.0, 3).nonzeros();
    assert_eq!(t, vec![0.0, 0.5, 1.0]);
    assert_eq!(eq(&x, 0.0).numel(), 1);
    // strided slices, bool as a matrix, reshape(x, n, m)
    let v = DM::new(vec![0.0, 1.0, 2.0, 3.0, 4.0]);
    assert_eq!(v.at(step(0.., 2)).nonzeros(), vec![0.0, 2.0, 4.0]);
    assert_eq!(DM::new(true).nonzeros(), vec![1.0]);
    assert_eq!(reshape(&v.at(..4), 2, 2).size2(), 2);
    assert_eq!(logic_not(&DM::new(0.0)).nonzeros(), vec![1.0]);
    assert_eq!(fabs(&DM::new(vec![-1.0, 2.0])).nonzeros(), vec![1.0, 2.0]);
    assert_eq!(fabs(&MX::sym("x")).str(), "fabs(x)");
    assert!(DM::new(2.0).nonzero() && MX::new(2.0).nonzero() && !SX::new(0.0).nonzero());
    // Value prints like Python
    let s = Value::Dict([("a".to_string(), Value::Str("b".into())), ("n".to_string(), Value::Int(3))].into());
    assert_eq!(s.to_string(), r#"{"a": "b", "n": 3}"#);
    assert_eq!(Value::Str("ok".into()).to_string(), "ok");
    assert_eq!(Value::Int(3).as_f64(), Some(3.0));
}

#[test]
fn defaults_with_none() {
    let x = MX::sym_vec("x", 3);
    assert_eq!((x.size1(), x.size2()), (3, 1));
    let opti = Opti::default();
    let v = opti.variable_with(2, 4, None);
    assert_eq!((v.size1(), v.size2()), (2, 4));
    let s = Sparsity::dense_with(3, None);
    assert_eq!(s.size2(), 1);
    let f = Function::new("f", vec![&x], vec![&x * 2.0]);
    let g = f.map_with(4, "serial");
    assert_eq!(g.size2_in(0), 4);
    let r = std::panic::catch_unwind(|| Opti::default().variable_with(None, 2, None));
    assert!(r.is_err(), "a value after None must panic");
}

#[test]
fn with_reaches_shorter_overloads() {
    let x = SX::sym("x");
    let a = SX::sym("a");
    // mtaylor(ex, x, a, order): the four-argument overload, through _with
    let t = mtaylor_with(&sin(&x), &x, &a, 2, None);
    assert_eq!(t.size(), (1, 1));
}

#[test]
fn jac_sparsity_forms() {
    let x = MX::sym_vec("x", 2);
    let f = Function::new("f", vec![&x], vec![&x * &x]);
    let all: Vec<Sparsity> = f.jac_sparsity_with(true);
    assert_eq!(all.len(), 1);
    assert_eq!(f.jac_sparsity().len(), 1);
    assert_eq!(f.jac_sparsity_block(0, 0).nnz(), 2);
    assert_eq!(f.jac_sparsity_block_with(0, 0, true).nnz(), 2);
}

#[test]
fn catch_errors() {
    let x = MX::sym("x");
    let f = Function::new("f", vec![&x], vec![&x * 2.0]);
    let e = catch(|| -> DM { f.eval((1.0, 2.0)) }).unwrap_err();
    assert!(e.message.contains("Incorrect number of inputs"), "{}", e);
    assert_eq!(catch(|| -> DM { f.eval((1.0,)) }).unwrap().nonzeros(), vec![2.0]);
}

#[test]
fn dm_full() {
    let c = DM::new(vec![vec![1.0, 2.0], vec![3.0, 4.0]]);
    assert_eq!(c.full(), vec![vec![1.0, 2.0], vec![3.0, 4.0]]);
    assert_eq!(DM::eye(2).full(), vec![vec![1.0, 0.0], vec![0.0, 1.0]]);
}

#[test]
fn conversions() {
    let a: DM = 2.0.into();
    let b: DM = vec![1.0, 2.0].into();
    let c: DM = vec![vec![1.0, 2.0], vec![3.0, 4.0]].into();
    assert_eq!(c.nonzeros(), vec![1.0, 3.0, 2.0, 4.0]);
    // numbers in a symbolic concatenation
    let u = MX::sym("u");
    let v: MX = vcat(vec![u.clone(), 2.0.into(), b.into()]);
    assert_eq!(v.size1(), 4);
    let s: SX = (&a).into();
    assert_eq!(s.str(), "2");
}

#[test]
fn names() {
    let c = DM::new(vec![vec![1.0, 2.0], vec![3.0, 4.0]]);
    assert_eq!(sum_axis(&c, 0).nonzeros(), vec![4.0, 6.0]);
    let x = MX::sym("x");
    let dae = dict! {"x" => &x, "ode" => -&x};
    assert_eq!(integrator("I", "rk", &dae).n_in(), integrator_grid("I", "rk", &dae, 0.0, 1.0).n_in());
}

#[test]
fn named_results_ordered() {
    let x = MX::sym("x");
    let f = Function::named("f", vec![&x], vec![&x * 2.0, &x + 1.0], vec!["x"], vec!["z", "a"]);
    let r: DMDict = f.eval(dict! {"x" => 1.0});
    assert_eq!(r.keys().collect::<Vec<_>>(), vec!["a", "z"]);
}

#[test]
fn opti_conic() {
    // the only constructor, its parameter defaulted
    assert!(catch(|| Opti::new("conic")).is_ok());
    let e = catch(|| Opti::new("lp")).err().unwrap();
    assert!(e.message.contains("Specified problem type"), "{}", e);
}

#[test]
fn dict_debug() {
    let m: std::collections::BTreeMap<String, Value> = [("a".to_string(), Value::Str("b".into())), ("n".to_string(), Value::Float(0.5))].into();
    assert_eq!(format!("{:?}", m), r#"{"a": "b", "n": 0.5}"#);
}

#[test]
fn panic_location() {
    thread_local!(static AT: std::cell::RefCell<Vec<String>> = Default::default());
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(|info| AT.with(|a| a.borrow_mut().push(info.location().unwrap().file().to_string()))));
    let x = MX::sym("x");
    let f = Function::new("f", vec![&x], vec![&x * 2.0]);
    let r = std::panic::catch_unwind(|| f.index_in("y"));
    let s = std::panic::catch_unwind(|| x.at(5));
    std::panic::set_hook(prev);
    assert!(r.is_err() && s.is_err());
    assert_eq!(AT.with(|a| a.borrow().clone()), vec![file!(); 2]);
}

fn make_opts(h: &MX) -> Dict {
    // a dict built from locals can be returned: it owns its values
    let local = MX::sym("local");
    dict! {"h" => h, "l" => &local, "nested" => dict! {"a" => 1, "b" => "s"}, "v" => vec![1.0, 2.0]}
}

#[test]
fn dict_owns_values() {
    let x = MX::sym("x");
    let f = Function::named("f", vec![&x], vec![&x * 2.0], vec!["x0"], vec!["xf"]);
    // reassigning a variable that the dict reads (was E0506)
    let mut xk = MX::sym("xk");
    for _ in 0..2 {
        let r: std::collections::HashMap<String, MX> = f.eval(dict! {"x0" => &xk});
        xk = r["xf"].clone();
        xk = f.eval::<std::collections::HashMap<String, MX>>(dict! {"x0" => &xk})["xf"].clone();
    }
    assert_eq!(xk.str(), "f(f(f(f(xk){0}){0}){0}){0}");
    // a temporary stored in the dict (was E0716)
    let d = dict! {"t" => &Sparsity::dense(2)};
    assert_eq!(d.0.len(), 1);
    // a dict returned from a function (was E0597)
    let o = make_opts(&x);
    assert_eq!(o.0.len(), 4);
}

struct Square;

impl CallbackImpl for Square {
    fn eval(&self, arg: Vec<DM>) -> Vec<DM> {
        vec![&arg[0] * &arg[0]]
    }
    fn get_name_in(&self, _i: i64) -> String {
        "x".into()
    }
}

#[test]
fn callbacks() {
    // Callback: overridden methods run in Rust, the others in C++
    let cb = Callback::from_impl(Square);
    cb.construct("sq");
    let y: DM = cb.eval([3.0]);
    assert_eq!(y.nonzeros(), vec![9.0]);
    assert_eq!(cb.name_in_at(0), "x");
    // a panic in Rust becomes a casadi error
    struct Bad;
    impl CallbackImpl for Bad {
        fn eval(&self, _arg: Vec<DM>) -> Vec<DM> {
            panic!("bad input")
        }
    }
    let bad = Callback::from_impl(Bad);
    bad.construct("bad");
    let r = Function::from(&bad).call(vec![DM::new(1.0)]);
    assert!(r.unwrap_err().to_string().contains("bad input"));
    // Opti iteration callback capturing non-Send values
    let opti = Opti::default();
    let x = opti.variable();
    opti.minimize(&power(&(&x - 3.0), 2.0));
    opti.solver_with("ipopt", dict! {"print_time" => false, "ipopt.print_level" => 0, "ipopt.sb" => "yes"}, None);
    let seen = std::rc::Rc::new(std::cell::RefCell::new(Vec::new()));
    let (s, o, xc) = (seen.clone(), opti.clone(), x.clone());
    opti.callback(move |i| s.borrow_mut().push((i, o.debug().value(&xc).to_double())));
    let sol = opti.solve();
    assert!((sol.value(&x).to_double() - 3.0).abs() < 1e-8);
    assert!(!seen.borrow().is_empty());
    opti.clear_callback();
}

#[test]
fn display_all_printable_classes() {
    let opti = Opti::default();
    let x = opti.variable();
    opti.minimize(&x * &x);
    assert_eq!(format!("{}", opti), opti.str());
    assert_eq!(format!("{:?}", opti.debug()), opti.debug().str());
    // unwrap_err needs Debug of the Ok type
    let e = catch(|| Opti::new("lp")).unwrap_err();
    assert!(!e.message.is_empty());
    assert_eq!(Slice::default().to_string(), Slice::default().str());
}

#[test]
fn opti_debug_casadi_solver() {
    let opti = Opti::default();
    let x = opti.variable();
    opti.minimize((&x - 1.0) * (&x - 1.0));
    opti.solver_with("ipopt", dict!{"print_time" => false}, dict!{"print_level" => 0, "sb" => "yes"});
    opti.solve();
    // Python's opti.debug.casadi_solver
    assert_eq!(opti.debug().casadi_solver().n_in(), 8);
}

#[test]
fn dict_clone_and_update() {
    let x = MX::sym("x");
    let opts = dict!{"allow_free" => false, "verbose" => false};
    // Python's dict(opts, allow_free=True)
    let mut more = opts.clone();
    more.insert("allow_free", true);
    let p = MX::sym("p");
    assert!(catch(|| Function::new_with("f", vec![&x], vec![&x * &p], &opts)).is_err());
    let f = Function::new_with("f", vec![&x], vec![&x * &p], &more);
    assert_eq!(f.get_free().len(), 1);
}

#[test]
fn value_compares_with_numbers() {
    let s = Value::Dict([("iter_count".to_string(), Value::Int(7)), ("t".to_string(), Value::Float(0.5))].into());
    let d = s.as_dict().unwrap();
    // Python's stats["iter_count"] < 10
    assert!(d["iter_count"] < 10 && d["iter_count"] == 7 && 3 < d["iter_count"]);
    assert!(d["t"] > 0.25 && d["t"] < d["iter_count"]);
    assert!(Value::Str("a".into()) < Value::Str("b".into()));
    assert!(Value::Str("a".into()).partial_cmp(&Value::Int(1)).is_none());
}

#[test]
fn vec_mat_forms() {
    let x = MX::sym_vec("x", 3);
    let a = SX::sym_mat("A", 2, 3);
    assert_eq!(((x.size1(), x.size2())), (3, 1));
    assert_eq!(((a.size1(), a.size2())), (2, 3));
    let opti = Opti::default();
    let v = opti.variable_vec(2);
    let p = opti.parameter_mat(2, 2);
    assert_eq!(((v.size1(), v.size2()), (p.size1(), p.size2())), ((2, 1), (2, 2)));
    let l = MX::sym_vec_list("l", 2, 3);
    assert_eq!(l.len(), 3);
    let d: DMDict = Function::new("f", vec![&x], vec![&x * 2.0]).call(DMDict::from([("i0".to_string(), DM::new(vec![1.0, 2.0, 3.0]))])).unwrap();
    assert_eq!(d["o0"].str(), "[2, 4, 6]");
}

#[test]
fn opti_debug_res_and_set_res() {
    let opti = Opti::default();
    let x = opti.variable();
    opti.minimize(&x * &x);
    opti.solver_with("ipopt", dict!{"print_time" => false}, dict!{"print_level" => 0, "sb" => "yes"});
    let sol = opti.solve();
    let _ = sol;
    let d = opti.debug();
    let mut r: DMDict = d.res();
    assert!(r.contains_key("x"));
    r.insert("f".to_string(), DM::new(5.0));
    d.set_res(r);
    assert_eq!(d.res()["f"].str(), "5");
}

#[test]
fn sym_by_shape() {
    // sym(name) is a scalar; sym_vec / sym_mat give the shape (no sym_with)
    assert_eq!(SX::sym("s").size(), (1, 1));
    assert_eq!(MX::sym("s").size(), (1, 1));
    assert_eq!(MX::sym_vec("v", 3).size(), (3, 1));
    assert_eq!(SX::sym_mat("m", 2, 3).size(), (2, 3));
    assert_eq!(MX::sym_sparsity("p", &Sparsity::diag(2)).nnz(), 2);
}

#[test]
fn opti_enums() {
    let opti = Opti::default();
    let x = opti.variable();
    let c = opti.debug().canon_expr(le(0.0, le(&x, 1.0)));
    let t: ConstraintType = c.type_();
    assert_eq!(t, ConstraintType::OPTI_DOUBLE_INEQUALITY);
    assert_eq!(t, OPTI_DOUBLE_INEQUALITY);
    assert_eq!(format!("{t:?}"), "OPTI_DOUBLE_INEQUALITY");
    opti.minimize(power(&x, 2.0));
    let d = opti.debug();
    d.bake();
    assert_eq!(d.active_symvar(VariableType::OPTI_VAR).len(), 1);
    assert!(d.active_symvar(OPTI_PAR).is_empty());
    assert_eq!(d.get_meta(&x).domain(), DomainType::OPTI_DOMAIN_REAL);
    // enums the API does not use stay integer constants
    assert_eq!(OP_ADD, x.op() * 0 + OP_ADD);
}

#[test]
fn opti_records_call_site() {
    let opti = Opti::default();
    let (x, l) = (opti.variable_vec(2), line!());
    let at = format!("called from {}:{}", file!(), l);
    assert!(opti.debug().describe(&x).contains(&at), "{}", opti.debug().describe(&x));
    let p = opti.parameter();
    assert!(opti.debug().describe(&p).contains(&format!("{}:{}", file!(), line!() - 1)));
    let g = le(&p, x.at(0));
    let l = line!() + 1;
    opti.subject_to(&g);
    let d = opti.debug().describe(&g);
    assert!(d.contains(&format!("called from {}:{}", file!(), l)), "{d}");
}

#[test]
fn eval_into_arrays() {
    let x = SX::sym("x");
    let f = Function::new("f", vec![&x], vec![&x * 2.0, &x + 1.0, sin(&x)]);
    // same-typed outputs: [DM; 3] instead of (DM, DM, DM)
    let [a, b, _c]: [DM; 3] = f.eval([1.0]);
    assert_eq!((a.to_double(), b.to_double()), (2.0, 2.0));
    let y = MX::sym("y");
    let [p, ..] = f.eval::<[MX; 3]>([&y]);
    // a turbofish instead of a typed let: f(y) + 1
    let q = f.eval::<[MX; 3]>([&y])[1].clone() + 1.0;
    assert_eq!((p.size(), q.size()), ((1, 1), (1, 1)));
}

#[test]
fn shf_spline_forms() {
    let f = shf_spline("F", vec![vec![0.0, 1.0, 2.0, 3.0]], vec![0.0, 1.0, 0.0, 2.0], 2, 1);
    let g = shf_spline_param_coeff("G", vec![vec![0.0, 1.0, 2.0, 3.0]], 2, 1);
    // the parametric form takes the coefficients as one more input
    assert_eq!(g.n_in(), f.n_in() + 1);
}
