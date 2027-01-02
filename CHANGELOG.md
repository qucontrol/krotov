# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

* Removed: Support for QuTiP 4. The package now requires QuTiP 5.1 or later. Result files that were written with `Result.dump` under QuTiP 4 cannot be loaded. See the [QuTiP changelog](https://qutip.readthedocs.io/en/stable/changelog.html) for how to adapt your own code to QuTiP 5. [[#135]]
* Removed: Support for Python 3.7 through 3.10. The minimum supported Python version is now Python 3.11.
* Removed: `krotov.objectives.FIX_QUTIP_932`. The underlying QuTiP issue is resolved, so that code setting this variable can simply be deleted. [[#135]]
* Changed: The package requires at least `numpy` 1.26 and `scipy` 1.12 [[#135]]
* Changed: `Objective.mesolve` converts array controls to a piecewise-constant QuTiP `Coefficient` on all platforms. The `options` keyword argument must now be a dict, as for `qutip.mesolve` [[#135]]
* Changed: `Objective.propagate` returns a QuTiP 5 `Result` object [[#135]]
* Changed: The documentation is now written in Markdown, and the page names no longer start with a number
* Changed: With Python 3.14 and later, multi-process parallelization on Linux no longer "forks" the current process by default, so that functions defined in a notebook or as a `lambda` may fail to transfer to the subprocesses. Call `krotov.parallelization.set_parallelization(start_method='fork')` for the earlier behavior [[#135]]
* Changed: After a keyboard interrupt (`Ctrl-C`, or "Interrupt Kernel" in a Jupyter notebook), `optimize_pulses` returns the `Result` from the last completed iteration, with the `message` `"Interrupted by user"`, instead of raising a `KeyboardInterrupt`. Thus, the code after the optimization now runs also after an interrupt. To stop a script, check `result.message`. Interrupting before the end of the initial forward propagation still raises a `KeyboardInterrupt` [[#128], [#150]]
* Added: Support for Python 3.13, 3.14, and 3.15 [[#135]]
* Added: Propagators that hold their state while stepping through the time grid, with the methods `'cheby'`, `'taylor'`, `'expm'`, and `'qutip'`. Use these by passing the name of a method, or `'auto'`, as `propagator` to `optimize_pulses` and `Objective.propagate`. This reduces the runtime of an optimization by an order of magnitude compared to `propagator=krotov.propagators.expm` for typical systems. Propagator functions continue to work as before [[#119], [#136]]
* Added: `krotov.propagators.init_prop` and the abstract base class `PWCPropagator` for stepping through a propagation manually, and for implementing custom propagation methods [[#119], [#136]]
* Added: Control functions can have the signature `f(t, E0, ...)` recommended by QuTiP 5, in addition to `f(t, args)` [[#135]]
* Added: The controls in the `objectives` can be in QuTiP's string format, e.g. `'E0 * sin(t)'`, or any other `qutip.Coefficient` object [[#2], [#148]]
* Added: Amplitude constraints, e.g., for a control that must be positive or within given limits, by using a `krotov.parameterizations.ParameterizedAmplitude` in the Hamiltonian. This also allows for a non-linear coupling to a control [[#23], [#149]]
* Fixed: `Objective.mesolve` ignored the `c_ops` argument on Windows and macOS [[#135]]
* Fixed: `krotov.mu.derivative_wrt_pulse` did not return the commutator for a Hamiltonian in combination with density matrices [[#136]]
* Fixed: `krotov.info_hooks.print_debug_information` crashed for a list of propagators [[#136]]
* Fixed: `optimize_pulses` raised a `ZeroDivisionError` if a state returned by the `chi_constructor` was zero, e.g., with `krotov.functionals.chis_ss` for an initial state that evolves into a state orthogonal to its `target` [[#137], [#143]]
* Fixed: The second-order update with a propagator function raised an exception for density matrices of composite systems [[#138], [#144]]
* Fixed: A control function that occurs in several terms of a Hamiltonian was treated as several independent controls if an earlier term contained an array as a control. Also, if the control was a method of an object, `extract_controls_mapping` found only one of the terms [[#139], [#145]]
* Fixed: `krotov.objectives.ensemble_objectives` dropped custom attributes such as `weight`. This changes the result of an ensemble optimization with weighted objectives. Delete the attribute from the new objectives to get the earlier behavior [[#140], [#146]]
* Fixed: The objectives in `Result.optimized_objectives` and from `Result.objectives_with_controls` did not have custom attributes such as `weight` [[#140], [#146]]
* Fixed: `krotov.conversions.discretize` modified the global warning filters, so that any later `ComplexWarning` was raised as an exception [[#141], [#147]]
* Fixed: When `optimize_pulses` ended with an exception, low-level numerical libraries remained limited to a single thread [[#128], [#150]]
* Fixed: With `krotov.parallelization.parallel_map_fw_prop_step`, a script could hang at exit if the optimization ended with an exception or an interrupt [[#150]]
* Fixed: On Linux, with `threadpoolctl` 3.6 or earlier, `optimize_pulses` often ignored a keyboard interrupt when using the `krotov.propagators.expm` propagator [[#128], [#150]]
* Fixed: `krotov.functionals.gate` raises a `ValueError` for density matrices, instead of returning the matrix of transition probabilities `|Uᵢⱼ|²`. Calculate the gate from the propagated Hilbert space basis states, or use `krotov.functionals.F_avg` for dissipative dynamics. If you need the transition probabilities, calculate the overlaps of the density matrices with `qutip.Qobj.overlap` [[#123]]
* Fixed: `krotov.functionals.F_avg` raised an exception for Hilbert space states in a logical subspace, and `krotov.functionals.gate` returned an object with incorrect `dims` for such states

## [v1.3.0] - 2024-06-03

* Fixed: `∫gₐdt` and total functional were reported incorrectly [[#96]] (thanks to [@daviehh](https://github.com/daviehh))
* Fixed: Restrict `qutip` to version 4. Support for `qutip 5.0` will be added in a later release
* Changed: Dropped support for Python 3.5 and Python 3.6
* Changed: The documentation will no longer be provided in PDF format
* Changed: Development is now organized around [hatch](https://hatch.pypa.io/latest/) instead of [tox](https://tox.wiki/en/latest/)

## [v1.2.1] - 2021-01-13

* Fixed: Crash when initializing discretized numpy-array controls [[#79]] (thanks to [@loganbvh](https://github.com/loganbvh))
* Fixed: Corrected definition of co-states in Dissipative Qubit Reset example [[#80]] (thanks to [Alberto Castro](https://www.bifi.es/~acastro/))
* Changed: Switched Testing and Documentation deployment from Travis to Github Actions [[#82]]

## [v1.2.0] - 2020-08-17

* Added: `via_midpoints` argument to `krotov.conversions.discretize` function
* Changed: Controls and update shapes are now discretized in a way that ensures numerical stability [[#74]] (thanks to [@zachmanson](https://github.com/zachmanson))
* Changed: Replaced `uniseg` dependency with `grapheme` [[#76]]

Note: due to the changes in the time discretization of the controls and update shapes, this version will generally not reproduce optimization results from previous versions to machine precision.

## [v1.1.0] - 2020-03-24

* Added: Support for Python 3.8
* Added: Support for QuTiP 4.5.0
* Added: Support for parallelization with [loky](https://loky.readthedocs.io/) [[#72]]
* Added: `krotov.parallelization.set_parallelization` function
* Added: `krotov.parallelization.parallel_map` function (improved implementation of QuTiP's `parallel_map`)
* Added: Ability to use [threadpoolctl](https://github.com/joblib/threadpoolctl) to limit unwanted threading
* Added: `limit_thread_pool` option to `krotov.optimize_pulses`
* Changed: `krotov.propagators.expm` now guarantees single-threaded execution

## [v1.0.0] - 2019-12-16

* Changed: Citation info now points to [SciPost paper](https://scipost.org/SciPostPhys.7.6.080) [[#61]]
* Added: parameters `col_formats` and `col_headers` to customize the output of `krotov.info_hooks.print_table` [[#65]]
* Added: info-hooks now have access to the additional arguments `propagator`, `chi_constructor`, `mu`, `sigma`, `iter_start`, and `iter_stop` [[#66]]
* Added: parameter `keep_original_objectives` to `krotov.objectives.ensemble_objectives` [[#67]]
* Added: "Related Software" in the documentation
* Changed: Documentation is now hosted on [gh-pages](https://qucontrol.github.io/krotov) and deployed by [Doctr](https://drdoctr.github.io) [[#68]]

## [v0.5.0] - 2019-12-04

* Changed: Documentation now contains all information from https://arxiv.org/abs/1902.11284v5
* Added: Allow to pass `args` to time-dependent control functions [[#56]] (thanks to [@timohillmann](https://github.com/timohillmann))
* Changed: Renamed `krotov.structural_conversions` to `krotov.conversions`
* Fixed: Crash when `krotov.optimize_pulses` is called with `iter_stop=0` [[#58]]
* Added: `krotov.result.Result` is now exposed at the top level of the API, as `krotov.Result` [[#59]] (thanks to [@nathanshammah](https://github.com/nathanshammah))
* Added: str-representation of `krotov.result.Result` now includes the total running time [[#60]] (thanks to [@nathanshammah](https://github.com/nathanshammah))

## [v0.4.1] - 2019-10-11

* Changed: Documentation now contains all information from https://arxiv.org/abs/1902.11284v4 [[#54]]
* Added: a PDF of the documentation is now available at https://github.com/qucontrol/krotov/tree/master/docs/pdf [[#52]] (thanks to [@TejasAvinashShetty](https://github.com/TejasAvinashShetty))

## [v0.4.0] - 2019-10-08

* Added: Support for Python 3.7
* Changed: The `'shape'` key in `pulse_options` was renamed to `'update_shape'`, to further avoid confusion between pulse shapes and update shapes.
* Changed: The `.adjoint` property of `Objective` is now a method
* Added: Ability to not use QuTiP `Qobj` objects, but arbitrary low-level objects instead.
* Changed: Printing an `Objective` now uses internal counters and a symbolic notation to identify objects shared between different objectives. [[#43]]
* Changed: `gate_objectives` now takes into account if target states are (reshuffled) basis states and does not create unnecessary new copies.
* Fixed: Two `Objective` instances that contain numpy arrays as controls can now be compared with `==` [[#44]]
* Fixed: Custom attributes (such as `weight`) are now preserved when copying an `Objective` [[#44]]
* Fixed: Calling `copy.deepcopy` on an `Objective` now preserves control functions [[#44]]
* Changed: The `Objective.mesolve` and `Objective.propagate` methods can now receive arguments `H` and `c_ops` to override the respective attributes of the objectives. This make is easier to analyze perform a robustness analysis, where the result of an optimization should be propagated under a perturbed Hamiltonian.
* Changed: The `print_table` and `print_debug_information` info-hooks now flush their output buffers after each iteration. As a result, when writing to a file, that file can be watched with `tail -f`.
* Changed: Redefine `tau_vals` as their complex conjugate, fixing a bug in `chis_ss` and `chis_sm` [[#46]]
* Fixed: Correctly calculate ∂H/∂ϵ if ϵ occurs in H multiple times [[#47]] (thanks to [@uiofgh](https://github.com/uiofgh))
* Fixed: Correctly calculate ∂H/∂ϵ=0 if the specific ϵ currently being updated does not occur in H [[#48]]
* Added: Method `objectives_with_controls` for `Result` object.

## [v0.3.0] - 2019-03-01

* Added: Preprint citation information (`krotov.__arxiv__`, `krotov.__citation__`, `krotov.__bibtex__`)
* Added: Ability to continue from a previous optimization [[#26]]
* Added: Parameter `out` to `print_table` info-hook
* Added: Parameter `finalize` to `Result.load`
* Added: Ability to dump optimization result every so many iterations (`dump_result` check-convergence routine)
* Added: `re-entrant` option for `DensityMatrixODEPropagator`
* Fixed: Discretize controls to float values [[#41]]
* Fixed: Fix overlap for non-Hermitian operators [[#39]]
* Fixed: Interface for passing `tau_vals` to `chi_constructor` [[#36]]
* Added: function `above_value` for convergence check [[#35]]

## [v0.2.0] - 2019-02-14

* Added: Implementation of all the standard functionals
* Added: The `info_hook` receives additional information, including ∫gₐ(t)dt [[#32]]
* Added: Initialization of objectives for gate optimization in Liouville space
* Added: A new propagator `DensityMatrixODEPropagator` for faster density matrix propagation
* Added: Support for "stateful" propagators by subclassing from `krotov.propagators.Propagator`
* Changed: more flexibility for parallelization [[#29]]
* Added: Support for the second-order pulse update
* Changed: The options for the controls (λₐ, update-shape) are now passed through a simplified `dict` interface, instead of a custom `PulseOptions` class.

## [v0.1.0] - 2018-12-24

* Initial release with complete implementation of first-order Krotov's method
* Support for state-to-state and gate optimization, for both closed and open systems

[Unreleased]: https://github.com/qucontrol/krotov/compare/v1.3.0..HEAD
[v1.3.0]: https://github.com/qucontrol/krotov/releases/tag/v1.3.0
[v1.2.1]: https://github.com/qucontrol/krotov/releases/tag/v1.2.1
[v1.2.0]: https://github.com/qucontrol/krotov/releases/tag/v1.2.0
[v1.1.0]: https://github.com/qucontrol/krotov/releases/tag/v1.1.0
[v1.0.0]: https://github.com/qucontrol/krotov/releases/tag/v1.0.0
[v0.5.0]: https://github.com/qucontrol/krotov/releases/tag/v0.5.0
[v0.4.1]: https://github.com/qucontrol/krotov/releases/tag/v0.4.1
[v0.4.0]: https://github.com/qucontrol/krotov/releases/tag/v0.4.0
[v0.3.0]: https://github.com/qucontrol/krotov/releases/tag/v0.3.0
[v0.2.0]: https://github.com/qucontrol/krotov/releases/tag/v0.2.0
[v0.1.0]: https://github.com/qucontrol/krotov/releases/tag/v0.1.0
[#2]: https://github.com/qucontrol/krotov/issues/2
[#23]: https://github.com/qucontrol/krotov/issues/23
[#26]: https://github.com/qucontrol/krotov/issues/26
[#29]: https://github.com/qucontrol/krotov/issues/29
[#32]: https://github.com/qucontrol/krotov/issues/32
[#35]: https://github.com/qucontrol/krotov/issues/35
[#36]: https://github.com/qucontrol/krotov/issues/36
[#39]: https://github.com/qucontrol/krotov/issues/39
[#41]: https://github.com/qucontrol/krotov/issues/41
[#43]: https://github.com/qucontrol/krotov/issues/43
[#44]: https://github.com/qucontrol/krotov/issues/44
[#46]: https://github.com/qucontrol/krotov/issues/46
[#47]: https://github.com/qucontrol/krotov/issues/47
[#48]: https://github.com/qucontrol/krotov/issues/48
[#52]: https://github.com/qucontrol/krotov/issues/52
[#54]: https://github.com/qucontrol/krotov/issues/54
[#56]: https://github.com/qucontrol/krotov/issues/56
[#58]: https://github.com/qucontrol/krotov/issues/58
[#59]: https://github.com/qucontrol/krotov/issues/59
[#60]: https://github.com/qucontrol/krotov/issues/60
[#61]: https://github.com/qucontrol/krotov/issues/61
[#65]: https://github.com/qucontrol/krotov/issues/65
[#66]: https://github.com/qucontrol/krotov/issues/66
[#67]: https://github.com/qucontrol/krotov/issues/67
[#68]: https://github.com/qucontrol/krotov/issues/68
[#72]: https://github.com/qucontrol/krotov/issues/72
[#74]: https://github.com/qucontrol/krotov/issues/74
[#76]: https://github.com/qucontrol/krotov/issues/76
[#79]: https://github.com/qucontrol/krotov/issues/79
[#80]: https://github.com/qucontrol/krotov/issues/80
[#82]: https://github.com/qucontrol/krotov/issues/82
[#96]: https://github.com/qucontrol/krotov/issues/96
[#119]: https://github.com/qucontrol/krotov/issues/119
[#123]: https://github.com/qucontrol/krotov/issues/123
[#128]: https://github.com/qucontrol/krotov/issues/128
[#135]: https://github.com/qucontrol/krotov/pull/135
[#136]: https://github.com/qucontrol/krotov/pull/136
[#137]: https://github.com/qucontrol/krotov/issues/137
[#138]: https://github.com/qucontrol/krotov/issues/138
[#139]: https://github.com/qucontrol/krotov/issues/139
[#140]: https://github.com/qucontrol/krotov/issues/140
[#141]: https://github.com/qucontrol/krotov/issues/141
[#143]: https://github.com/qucontrol/krotov/pull/143
[#144]: https://github.com/qucontrol/krotov/pull/144
[#145]: https://github.com/qucontrol/krotov/pull/145
[#146]: https://github.com/qucontrol/krotov/pull/146
[#147]: https://github.com/qucontrol/krotov/pull/147
[#148]: https://github.com/qucontrol/krotov/pull/148
[#149]: https://github.com/qucontrol/krotov/pull/149
[#150]: https://github.com/qucontrol/krotov/pull/150
