//! Allocation-free evaluation on slices, like Python's f.buffer()
use crate::{ffi, rt, Function, FunctionBuffer};
use rt::ToRV;

impl Function {
    /// A FunctionBuffer: repeated evaluations on caller-owned slices, without allocation
    pub fn buffer(&self) -> FunctionBuffer {
        FunctionBuffer::new(self)
    }
}

impl FunctionBuffer {
    /// Evaluates on the nonzeros of each input (arg) into those of each output (res), column-major;
    /// returns ret(), 0 on success. A slice smaller than its input or output panics.
    #[track_caller]
    pub fn eval(&mut self, arg: &[&[f64]], res: &mut [&mut [f64]]) -> i64 {
        for (i, a) in arg.iter().enumerate() {
            let b = rt::RV::f64_buffer(a.as_ptr() as *mut f64, a.len());
            rt::call_or_panic(ffi::swigrs_FunctionBuffer_set_arg, vec![self.to_rv(), (i as i64).to_rv(), b], 0);
        }
        for (i, r) in res.iter_mut().enumerate() {
            let b = rt::RV::f64_buffer(r.as_mut_ptr(), r.len());
            rt::call_or_panic(ffi::swigrs_FunctionBuffer_set_res, vec![self.to_rv(), (i as i64).to_rv(), b], 0);
        }
        rt::call_or_panic(ffi::swigrs_FunctionBuffer__eval, vec![self.to_rv()], 0);
        self.ret()
    }
}
