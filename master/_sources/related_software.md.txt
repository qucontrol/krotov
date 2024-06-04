# Related Software

Is there any software missing from this list? [Open an issue!](https://github.com/qucontrol/krotov/issues/new?assignees=&labels=documentation&template=related-software.md&title=)

## Other implementations of quantum control

- [QDYN](https://www.qdyn-library.net) (Fortran): Package for quantum dynamics and control. The implementation of the {mod}`krotov` package was inspired by QDYN.
- [QuTiP](https://qutip.org) (Python): Quantum Toolbox in Python {cite}`JohanssonCPC2012,JohanssonCPC2013`. Provides the basic data structures for the {mod}`krotov` package. The add-on package [`qutip-qtrl`](https://qutip-qtrl.readthedocs.io) contains implementations of {ref}`GRAPE <grape-in-qutip>` and {ref}`CRAB <gradient-free-optimization>`.
- [WavePacket](https://sourceforge.net/p/wavepacket/wiki/Home/) (Matlab) {cite}`SchmidtCPC2018`: Implementation of {ref}`monotonically converging iterative schemes <iterative-schemes>` for wavepacket dynamics
- [DYNAMO](https://github.com/shaimach/Dynamo) (Matlab) {cite}`MachnesPRA11`: Implementation of {ref}`grape`, including concurrent/sequential/hybrid schemes
- [QEngine](https://gitlab.com/quatomic/qengine) (C++) {cite}`SorensenCPC2019`: Implementation of {ref}`"GRadient Optimization Using Parametrization" (GROUP) <grape>` {cite}`SorensenPRA2018`
- [Juqbox.jl](https://github.com/LLNL/Juqbox.jl) (Julia) {cite}`AndersPeterssonSJSC2022`: Quantum optimal control framework implementing methods developed at LLNL (symplectic time integration, parameterization of the control functions using B-splines with carrier waves)
- [Quandary](https://github.com/LLNL/quandary) (C++): Optimal control for open and closed quantum systems for controls as B-spline polynomials
- [C3](https://github.com/q-optimize/c3) (Python) {cite}`WittlerPRA2021`: An integrated toolset for control, calibration, and characterization
- [QuantumControl.jl](https://github.com/JuliaQuantumControl/QuantumControl.jl) (Julia): Framework for quantum control, within the [JuliaQuantumControl org](https://github.com/JuliaQuantumControl)
- [Krotov.jl](https://github.com/JuliaQuantumControl/Krotov.jl) (Julia): Reimplementation of this package in Julia, with further features such as automatic differentiation. Part of the [JuliaQuantumControl org](https://github.com/JuliaQuantumControl).
- [QControl.jl](https://github.com/Phionx/QControl.jl) (Julia): Quantum control via constrained trajectory optimization
- [qontrol](https://github.com/dkweiss31/qontrol) (Python): Quantum optimal control package built on top of [dynamiqs](https://github.com/dynamiqs/dynamiqs), using JAX
- [PRONTO.jl](https://github.com/narijauskas/PRONTO.jl) (Julia): PRojection-Operator-Based Newton's Method for Trajectory Optimization
- [Piccolo.jl](https://github.com/harmoniqs/Piccolo.jl) (Julia): Quantum optimal control using the Padé Integrator Collocation (Piccolo) method

Also:

- [Pulser](https://github.com/pasqal-io/Pulser) (Python) {cite}`SilverioQ2022`: Framework for composing, simulating, and executing pulse sequences for neutral-atom quantum devices
- [Bloqade.jl](https://github.com/QuEraComputing/Bloqade.jl) (Julia): Quantum dynamics on neutral-atom architectures
- [Mitiq](https://github.com/unitaryfoundation/mitiq) (Python): Toolkit for implementing error mitigation techniques on quantum computers
- [QuantumOptics.jl](https://github.com/qojulia/QuantumOptics.jl) (Julia): Framework to simulate various kinds of open quantum systems, inspired by QuTiP
- [QuantumToolbox.jl](https://github.com/qutip/QuantumToolbox.jl) (Julia): Translation of QuTiP to Julia, aiming to preserve the QuTiP API as closely as possible
- [QuantumSavory.jl](https://qs.quantumsavory.org/stable/) (Julia): Multi-formalism simulator for noisy quantum communication and computation hardware
- [QuanEstimation](https://github.com/QuanEstimation/QuanEstimation) (Python/Julia): Toolkit for quantum parameter estimation

## Accessories

The following packages integrate closely with {mod}`krotov`.

- [weylchamber](https://github.com/qucontrol/weylchamber) (Python): Package for analyzing two-qubit gates in the Weyl chamber. Provides {ref}`Local-Invariants <howto-li-optimization>` and {ref}`Perfect Entangler <howto-pe-optimization>` functionals for use with {mod}`krotov`.
