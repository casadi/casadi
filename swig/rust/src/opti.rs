//! Opti iteration callbacks from closures, like Python's opti.callback(f)
use crate::{rt, Opti, OptiCallback, OptiCallbackImpl, Value};
use std::cell::RefCell;
use std::collections::HashMap;

// Opti is not Send, and solve() runs the callback on the calling thread, so the closure
// never leaves the thread that created it.
struct SameThread<F>(F);
unsafe impl<F> Send for SameThread<F> {}
unsafe impl<F> Sync for SameThread<F> {}

impl<F: Fn(i64) + 'static> OptiCallbackImpl for SameThread<F> {
    fn call(&self, i: i64) {
        (self.0)(i)
    }
}

thread_local! {
    // The callback of each Opti problem: Opti only keeps a raw pointer to it
    static CALLBACKS: RefCell<HashMap<i64, OptiCallback>> = RefCell::new(HashMap::new());
}

impl Opti {
    /// Runs f(i) after every solver iteration i, e.g. to print `opti.debug().value(&x)`
    ///
    /// The callback lives until it is replaced or `clear_callback()` is called; a closure
    /// that captures this Opti keeps the problem alive until then.
    pub fn callback(&self, f: impl Fn(i64) + 'static) {
        let cb = OptiCallback::from_impl(SameThread(f));
        self.callback_class_with(&cb);
        let old = CALLBACKS.with(|c| c.borrow_mut().insert(self.__hash__(), cb));
        drop(old);
    }

    /// Removes the iteration callback
    pub fn clear_callback(&self) {
        self.callback_class();
        let old = CALLBACKS.with(|c| c.borrow_mut().remove(&self.__hash__()));
        drop(old);
    }
}

/// Records the call site in the user dict of x, so describe() ends with ", called from ..."
pub(crate) fn record_caller(opti: &impl rt::ToRV, x: &impl rt::ToRV, at: &std::panic::Location) {
    let frame = [("file", Value::Str(at.file().into())), ("line", Value::Int(at.line() as i64)), ("name", Value::Str("Unknown".into()))];
    let frame = Value::Dict(frame.into_iter().map(|(k, v)| (k.to_string(), v)).collect());
    let meta = Value::Dict([("stacktrace".to_string(), Value::List(vec![frame]))].into());
    crate::raw::Opti_update_user_dict(vec![opti.to_rv(), x.to_rv(), rt::ToRV::to_rv(&meta)]).unwrap();
}
