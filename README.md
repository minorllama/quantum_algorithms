# Quantum algorithms
<p>
<a href="#what-im-looking-for"><img src="https://img.shields.io/badge/status-work_in_progress-ea7233?style=flat&labelColor=555555" alt="Work in progress"></a>
  
![work in progress](static/quantum_algorithms.svg)
</p>


Examples of quantum circuits, simulation, noise, and cryptography. The notebooks and scripts are independent experiments using different frameworks; the repository also contains a Rust implementation of generalized Goppa codes and a wrapper around a Classic McEliece key encapsulation mechanism (KEM). The examples run locally in simulators and do not require a quantum computer.

## Getting started

There is no single pinned environment for every example. Create an environment for the example you want to run and install its dependencies. For example, to run the QFT and BB84 notebooks with Python and `uv`:

```sh
uv venv
source .venv/bin/activate
uv pip install jupyterlab ipykernel numpy matplotlib qiskit
jupyter lab
```

Open a notebook and run its cells in order. Install the additional packages listed below for other examples; framework and Python version compatibility can vary. To make an activated `uv` environment available as a named Jupyter kernel in VS Code or another Jupyter client:

```sh
uv pip install ipykernel
python -m ipykernel install --user --name=quantum-algorithms --display-name="Quantum algorithms"
```

## Notebooks

- [Quantum Fourier transform and phase estimation](qft_qpe_qiskit.ipynb): Introduces Qiskit qubit and bit-string conventions and constructs and checks a quantum Fourier transform. Despite the title, the current notebook does not yet implement phase estimation.
  - Dependencies: `qiskit`
- [Noisy teleportation](noisy_teleportation.ipynb): Uses density matrices to simulate teleportation through a Bell pair with phase-flip or depolarizing noise, plotting the recovered-state fidelity.
  - Dependencies: `qutip`, `qutip-qip`
- [BB84 theory and simulation](qkd_bb84_theory_and_simulation.ipynb): Simulates preparation, measurement, sifting, intercept–resend and channel noise, then illustrates error estimation, reconciliation and privacy amplification.
  - Dependencies: NumPy and Matplotlib

The BB84 notebook uses idealized assumptions and toy postprocessing to explain the concepts; it is not a complete, secure QKD implementation. In particular, real systems need authenticated classical communication, device models and a finite-key security analysis.

## Python scripts

Run these from the repository root after installing the indicated packages:

- [gqsp_cudaq.py](gqsp_cudaq.py): Synthesizes generalized quantum signal processing rotations for a polynomial and checks the ancilla-zero block against `P(U)` for single- and multi-qubit examples. Its FFT synthesis targets low-to-moderate degrees and strictly bounded polynomials; a complementary polynomial can also be supplied. The examples select CUDA-Q's `qpp-cpu` target.
  - Dependencies: `cudaq`, `numpy`
- [noisy_qaoa.py](noisy_qaoa.py): Optimizes a small MaxCut QAOA circuit and compares ideal simulation with two equivalent two-qubit dephasing implementations: an Aer noise model and explicit channels.
  - Dependencies: `qiskit`, `qiskit-aer`, `numpy`, `scipy`, `networkx`
- [tensorflow_quantum_pqc_example.py](tensorflow_quantum_pqc_example.py): Trains a one-qubit parametrized circuit to distinguish the states `|+⟩` and `|−⟩` using TensorFlow Quantum and parameter-shift gradients.
  - Dependencies: TensorFlow Quantum, TensorFlow, `tf-keras`, Cirq, SymPy

For example:

```sh
python gqsp_cudaq.py
python noisy_qaoa.py
python tensorflow_quantum_pqc_example.py
```

The TensorFlow Quantum script notes a working Python 3.12 combination of `numpy==2.0.2`, `tensorflow==2.18.1`, `tf-keras==2.18.0`, and `tensorflow-quantum==0.7.6`; it enables legacy Keras before importing TensorFlow. A separate environment is useful because these versions may conflict with other frameworks.

## Post-quantum cryptography

[post-quantum-cryptography/mceliece](post-quantum-cryptography/mceliece) is a Rust crate with two distinct components:

- `lg` constructs binary generalized Goppa codes and provides parity checks, syndromes, encoding, and bounded-distance decoding. Polynomial coefficients are ordered from low degree to high degree.
- `kem` wraps the `mceliece348864` Classic McEliece implementation in `classic-mceliece-rust`, providing key generation, encapsulation, decapsulation and byte conversion. A same-length invalid ciphertext follows the backend's implicit-rejection behavior.

Build the Rust library from its directory with a Rust toolchain and Cargo:

```sh
cd post-quantum-cryptography/mceliece
cargo build
```

The optional PyO3 bindings expose `LgCode`, `keypair`, `encapsulate`, and `decapsulate`. On Linux, one way to build and run the included demonstration from the crate directory is:

```sh
cargo build --features python
cp target/debug/libmceliece.so ./mceliece.so
python examples/demo.py
```

The extension requires a compatible Python installation and development environment; shared-library names and loading steps differ by platform. The demo exercises code correction, KEM round-trip, rejection behavior and length checks. These examples are for exploration; they do not establish that this repository or its bindings are suitable for production cryptography.




<p>
  
  ![work in progress](static/author.svg)
  
  <a href="#what-im-looking-for"><img src="https://img.shields.io/badge/open_to-full--time_roles_%26_contracts-ea7233?style=flat&labelColor=555555" alt="Open to full-time roles and contracts"></a>
</p>
