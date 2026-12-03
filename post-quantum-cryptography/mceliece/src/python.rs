use crate::{
    kem,
    lg::{LgCode, LgError},
};
use pyo3::{
    create_exception,
    exceptions::{PyRuntimeError, PyValueError},
    prelude::*,
    types::{PyBytes, PyList, PyModule},
};

create_exception!(mceliece, DecodeError, PyValueError);

fn lg_error(error: LgError) -> PyErr {
    match error {
        LgError::InvalidInput(message) => PyValueError::new_err(message),
        LgError::NoErrorInDecodingRadius => DecodeError::new_err(error.to_string()),
    }
}

fn kem_error(error: kem::KemError) -> PyErr {
    match error {
        kem::KemError::Length { .. } => PyValueError::new_err(error.to_string()),
        _ => PyRuntimeError::new_err(error.to_string()),
    }
}

#[pyclass(name = "LgCode", module = "mceliece", frozen)]
struct PyLgCode(LgCode);

#[pymethods]
impl PyLgCode {
    /// Construct a binary generalized Goppa code. Coefficients are low degree first.
    #[new]
    fn new(field_modulus: u32, goppa: Vec<u16>, locators: Vec<Vec<u16>>) -> PyResult<Self> {
        LgCode::new(field_modulus, goppa, locators)
            .map(Self)
            .map_err(lg_error)
    }

    #[getter]
    fn length(&self) -> usize {
        self.0.length()
    }

    #[getter]
    fn dimension(&self) -> usize {
        self.0.dimension()
    }

    #[getter]
    fn decoding_radius(&self) -> usize {
        self.0.decoding_radius()
    }

    /// Return the binary parity-check matrix as a list of rows.
    fn parity_check<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let rows = self
            .0
            .parity_check()
            .into_iter()
            .map(|row| PyList::new(py, row))
            .collect::<PyResult<Vec<_>>>()?;
        PyList::new(py, rows)
    }

    /// Return the syndrome as a list of field coefficients.
    fn syndrome(&self, word: Vec<u8>) -> PyResult<Vec<u16>> {
        self.0.syndrome(&word).map_err(lg_error)
    }

    fn encode<'py>(&self, py: Python<'py>, message: Vec<u8>) -> PyResult<Bound<'py, PyList>> {
        PyList::new(py, self.0.encode(&message).map_err(lg_error)?)
    }

    /// Return (corrected_codeword, zero_based_error_positions).
    fn decode<'py>(
        &self,
        py: Python<'py>,
        received: Vec<u8>,
    ) -> PyResult<(Bound<'py, PyList>, Vec<usize>)> {
        let (word, indices) = self.0.decode(&received).map_err(lg_error)?;
        Ok((PyList::new(py, word)?, indices))
    }
}

type BytesPair<'py> = (Bound<'py, PyBytes>, Bound<'py, PyBytes>);

/// Return (public_key, secret_key) as bytes.
#[pyfunction]
fn keypair(py: Python<'_>) -> PyResult<BytesPair<'_>> {
    let (pk, sk) = py.allow_threads(kem::keypair).map_err(kem_error)?;
    Ok((PyBytes::new(py, pk.as_ref()), PyBytes::new(py, sk.as_ref())))
}

/// Return (ciphertext, shared_secret) as bytes.
#[pyfunction]
fn encapsulate<'py>(py: Python<'py>, public_key: &[u8]) -> PyResult<BytesPair<'py>> {
    let pk = kem::public_key_from_bytes(public_key).map_err(kem_error)?;
    let (ct, shared) = py
        .allow_threads(move || kem::encapsulate(&pk))
        .map_err(kem_error)?;
    Ok((
        PyBytes::new(py, ct.as_ref()),
        PyBytes::new(py, shared.as_ref()),
    ))
}

/// Recover the shared secret from ciphertext and secret key bytes.
#[pyfunction]
fn decapsulate<'py>(
    py: Python<'py>,
    ciphertext: &[u8],
    secret_key: &[u8],
) -> PyResult<Bound<'py, PyBytes>> {
    let ct = kem::ciphertext_from_bytes(ciphertext).map_err(kem_error)?;
    let sk = kem::secret_key_from_bytes(secret_key).map_err(kem_error)?;
    let shared = py.allow_threads(move || kem::decapsulate(&ct, &sk));
    Ok(PyBytes::new(py, shared.as_ref()))
}

#[pymodule]
fn mceliece(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyLgCode>()?;
    module.add("DecodeError", module.py().get_type::<DecodeError>())?;
    module.add("PARAMETER_SET", kem::PARAMETER_SET)?;
    module.add("PUBLIC_KEY_BYTES", kem::PUBLIC_KEY_BYTES)?;
    module.add("SECRET_KEY_BYTES", kem::SECRET_KEY_BYTES)?;
    module.add("CIPHERTEXT_BYTES", kem::CIPHERTEXT_BYTES)?;
    module.add("SHARED_SECRET_BYTES", kem::SHARED_SECRET_BYTES)?;
    module.add_function(wrap_pyfunction!(keypair, module)?)?;
    module.add_function(wrap_pyfunction!(encapsulate, module)?)?;
    module.add_function(wrap_pyfunction!(decapsulate, module)?)?;
    Ok(())
}
