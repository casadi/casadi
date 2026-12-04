// The API as Python has it: tuples for output arguments, options, plugins, callbacks, dynamic values
use casadi::*;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

fn quiet() -> Dict {
    dict! {"print_time" => false, "ipopt.print_level" => 0, "ipopt.sb" => "yes"}
}

#[test]
fn output_arguments_are_tuples() {
    let x = SX::sym_with("x", 2, None);
    let (h, g) = hessian(&(sumsqr(&x) * x.at(0)), &x);
    assert_eq!((h.size(), g.size()), ((2, 2), (2, 1)));
    let (q, r) = qr(&DM::new(vec![vec![3.0, 0.0], vec![4.0, 5.0]]));
    assert!((mtimes(&q, &r) - DM::new(vec![vec![3.0, 0.0], vec![4.0, 5.0]])).nonzeros().iter().all(|e| e.abs() < 1e-12));
    let (row, col) = Sparsity::banded(3, 1).get_triplet();
    assert_eq!((row.len(), col.len()), (7, 7));
    let (nb, rowperm, colperm, rowblock, colblock, _, _) = Sparsity::banded(3, 1).btf();
    assert_eq!((nb, rowperm.len(), colperm.len(), rowblock, colblock), (1, 3, 3, vec![0, 3], vec![0, 3]));
    let y = MX::sym("y");
    let (a, b) = linear_coeff(&(2.0 * &y + 3.0), &y);
    assert_eq!((a.to_DM().to_double(), b.to_DM().to_double()), (2.0, 3.0));
}

#[test]
fn function_options() {
    let x = MX::sym("x");
    let f = Function::new_with("f", vec![&x], vec![2.0 * &x], dict! {"default_in" => vec![7.0]});
    assert_eq!(f.default_in(0), 7.0);
    let e = catch(|| Function::new_with("f", vec![&x], vec![&x], dict! {"no_such_option" => 1})).err().unwrap();
    assert!(e.message.contains("Unknown option: no_such_option"), "{}", e);
    // dict form, as Function('f', {'x': x, 'y': y}, ['x'], ['y'])
    let g = Function::from_dict("g", dict! {"x" => &x, "y" => sin(&x)}, vec!["x"], vec!["y"]);
    assert_eq!(g.eval::<f64>([0.0]), 0.0);
}

#[test]
fn plugins() {
    assert!(has_nlpsol("ipopt"));
    assert!(!has_nlpsol("no_such_plugin"));
    let x = MX::sym("x");
    let e = catch(|| nlpsol("s", "no_such_plugin", &dict! {"x" => &x, "f" => &x})).err().unwrap();
    assert!(e.message.contains("Plugin 'no_such_plugin' is not found"), "{}", e);
}

#[test]
fn conversion_operators() {
    assert_eq!(MX::new(DM::new(vec![1.0, 2.0])).to_DM().nonzeros(), vec![1.0, 2.0]);
    assert_eq!(MX::new(2.5).to_double(), 2.5);
    assert_eq!(DM::new(3.0).to_int(), 3);
    assert_eq!(SX::new(4.0).to_double(), 4.0);
    assert!(catch(|| DM::new(vec![1.0, 2.0]).to_double()).is_err());
}

struct Outputs(usize);

impl CallbackImpl for Outputs {
    fn eval(&self, arg: Vec<DM>) -> Vec<DM> {
        vec![arg[0].clone(); self.0]
    }
}

#[test]
fn callback_errors() {
    for (n, msg) in [(2, "Expected 1 outputs, got 2"), (0, "Expected 1 outputs, got 0")] {
        let cb = Callback::from_impl(Outputs(n));
        cb.construct("cb");
        let e = Function::from(&cb).call(vec![DM::new(1.0)]).unwrap_err();
        assert!(e.message.contains(msg), "{}", e);
    }
    // the Function outlives the Callback: an error, not a dangling object
    let f = {
        let cb = Callback::from_impl(Outputs(1));
        cb.construct("gone");
        Function::from(&cb)
    };
    let e = f.call(vec![DM::new(1.0)]).unwrap_err();
    assert!(e.message.contains("Callback object has been deleted"), "{}", e);
}

#[test]
fn vectors_in_values_are_lists() {
    // std::vector<double> in a dict is a list, as std::vector<casadi_int> already was
    let info = DM::new(vec![1.0, 2.0]).info();
    assert_eq!(info["data"], Value::List(vec![Value::Float(1.0), Value::Float(2.0)]));
    assert_eq!(info["sparsity"].as_dict().unwrap()["colind"], Value::List(vec![Value::Int(0), Value::Int(2)]));
    assert_eq!(format!("{:?}", info["data"]), "[1.0, 2.0]");
    let x = MX::sym("x");
    let s = nlpsol_with("s", "ipopt", &dict! {"x" => &x, "f" => (&x - 1.0) * (&x - 1.0)}, quiet());
    s.call(&dict! {"x0" => 0.0}).unwrap();
    let obj = s.stats()["iterations"].as_dict().unwrap()["obj"].clone();
    let obj: Vec<f64> = obj.as_list().expect("a list of floats").iter().map(|v| v.as_f64().unwrap()).collect();
    assert_eq!(obj.last(), Some(&0.0));
}

#[test]
fn values_from_host_values() {
    let mut files: BTreeMap<String, Value> = BTreeMap::new();
    files.insert("a.so".into(), format!("binaries/{}", "a.so").into());
    files.insert("n".into(), 3.into());
    files.insert("v".into(), vec![1.0, 2.0].into());
    files.insert("b".into(), true.into());
    assert_eq!(format!("{:?}", files), r#"{"a.so": "binaries/a.so", "b": true, "n": 3, "v": [1.0, 2.0]}"#);
    assert_eq!(Value::from("s").as_str(), Some("s"));
    // a float prints as one
    assert_eq!(Value::Float(2.0).to_string(), "2.0");
}

struct Iterations(Arc<AtomicUsize>);

impl CallbackImpl for Iterations {
    fn get_n_in(&self) -> i64 {
        nlpsol_n_out()
    }
    fn get_n_out(&self) -> i64 {
        1
    }
    fn get_name_in(&self, i: i64) -> String {
        nlpsol_out_with(i)
    }
    fn get_sparsity_in(&self, i: i64) -> Sparsity {
        match nlpsol_out_with(i).as_str() {
            "f" | "x" | "lam_x" => Sparsity::dense(1),
            _ => Sparsity::new(0, 0),
        }
    }
    fn eval(&self, _arg: Vec<DM>) -> Vec<DM> {
        self.0.fetch_add(1, Ordering::SeqCst);
        vec![DM::new(0.0)]
    }
}

struct Square;

impl CallbackImpl for Square {
    fn eval(&self, arg: Vec<DM>) -> Vec<DM> {
        vec![&arg[0] * &arg[0]]
    }
}

#[test]
fn callback_is_a_function() {
    // where a Function goes, a Callback goes, as in Python
    let sq = Callback::from_impl(Square);
    sq.construct("sq");
    let x = MX::sym("x");
    let id = Function::new("id", vec![&x], vec![&x]);
    let g = Function::if_else("g", &sq, &id);
    assert_eq!(g.eval::<f64>((1.0, 3.0)), 9.0);
    assert_eq!(g.eval::<f64>((0.0, 3.0)), 3.0);
    // ... also in options: {"iteration_callback": cb}
    let n = Arc::new(AtomicUsize::new(0));
    let it = Callback::from_impl(Iterations(n.clone()));
    it.construct("it");
    let mut opts = quiet();
    opts.insert("iteration_callback", &it);
    let s = nlpsol_with("s", "ipopt", &dict! {"x" => &x, "f" => (&x - 1.0) * (&x - 1.0)}, opts);
    s.call(&dict! {"x0" => 0.0}).unwrap();
    assert!(n.load(Ordering::SeqCst) > 0);
}

#[test]
fn borrowed_maps_in_dicts() {
    let mut ipopt: BTreeMap<String, Value> = BTreeMap::new();
    ipopt.insert("print_level".into(), 0.into());
    ipopt.insert("sb".into(), "yes".into());
    let x = MX::sym("x");
    let s = nlpsol_with("s", "ipopt", &dict! {"x" => &x, "f" => &x * &x}, dict! {"print_time" => false, "ipopt" => &ipopt});
    assert!(s.call(&dict! {"x0" => 1.0}).unwrap()["x"].to_double().abs() < 1e-6);
    assert_eq!(ipopt.len(), 2);
}
