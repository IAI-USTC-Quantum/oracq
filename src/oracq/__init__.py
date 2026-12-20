"oracq: Python generators and a modular register-level IR."

from oracq.algorithms.common.arithmetic import (
    FixedFormat,
    arithmetic_native_registry,
    fixed_arithmetic,
)
from oracq.algorithms.common.unsigned_sum import UnsignedSumCost, unsigned_sum
from oracq.algorithms.input_model.contracts import (
    AlgorithmContract,
    ContractError,
    ContractIssue,
    ContractReport,
    InputRequirement,
    OracleCapabilities,
    OracleSpec,
    ProtocolContract,
    ResolvedInputs,
    describe_oracle,
    requires,
)
from oracq.algorithms.input_model.fields import FieldOracleInput
from oracq.algorithms.input_model.geometry import Boundary, CartesianGridND, SpatialMesh
from oracq.algorithms.input_model.graph_mesh import CSR, SparseGraphMesh
from oracq.algorithms.input_model.interfaces import UnitaryView
from oracq.algorithms.input_model.manifest import (
    BlockEncodingContract,
    ContractManifest,
    Evidence,
    EvidenceTier,
    ExactConstant,
    MemoryBankContract,
    ReversibleOracle,
    ReversibleOracleContract,
    StatePrepContract,
    UnitaryContract,
    restore_view,
)
from oracq.algorithms.input_model.ode import (
    EvolutionProblem,
    GeneratorInput,
    MatrixInput,
    ODELayout,
    ODEProblem,
    OracleGeneratorInput,
    PreparedGenerator,
    QRAMMatrixConfig,
    QRAMMatrixInput,
)
from oracq.algorithms.input_model.operators import (
    BlockEncoding,
    Generator,
    block_encoding,
    identity,
    linear_combination,
    pauli_x,
    product,
    scale,
    zero,
)
from oracq.algorithms.input_model.oracles import StateOracle, StatePreparation, XorDatabase, declare
from oracq.algorithms.input_model.pde import (
    ArrayInput,
    InitialInput,
    InitialLayout,
    OracleInput,
    PDEGrid,
    PDEProblem,
    PreparedInitial,
    QRAMInput,
    QRAMInputConfig,
    UniformGrid1D,
    UniformInput,
    UnstructuredGrid,
    UnstructuredGridConfig,
)
from oracq.algorithms.input_model.qdata import QMatrix, QVector
from oracq.algorithms.qlss.qlss import (
    BlockSystem,
    LinearSystem,
    QLSSProtocol,
    QLSSSolver,
    SolveResult,
    SparseSystem,
    SpectralPromise,
    make_qsvt_qlss,
)
from oracq.algorithms.qml.recommendation import (
    KPRecommendationConfig,
    RecommendationResult,
    kp_recommendation,
    sigma_from_phase,
)
from oracq.algorithms.qnlss.newton import (
    NewtonFunction,
    NewtonPatch,
    NewtonStep,
    NewtonTree,
    newton_linear_step,
)
from oracq.algorithms.qode.ode import QODEProblem, QODEProtocol, QODESolver
from oracq.algorithms.qode.planning import (
    ErrorBudget,
    ReadoutPlan,
    SolverPlan,
    segmented_hamiltonian,
)
from oracq.algorithms.qode.solver import (
    LinearODEMethod,
    ODECircuit,
    ODEConfig,
    ODEMethod,
    ODEResult,
    ODESolveInstance,
    PreparedODE,
    compare_evolution_plans,
    qode_solve,
)
from oracq.algorithms.qpde.solver import (
    PDECircuit,
    PDEMethod,
    PDEResult,
    PDESolveInstance,
    PreparedPDE,
    QHAMConfig,
    QHAMMethod,
    qpde_solve,
)
from oracq.infrastructure.backends import (
    OriginIRArtifact,
    StrictArtifact,
    export_originir,
    export_strict,
    quantikz,
    run_originir,
)
from oracq.infrastructure.backends.basis import export_toffoli_u3_cz
from oracq.infrastructure.backends.pysparq import run_pysparq, run_pysparq_rir
from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.circuit import (
    Circuit,
    Memory,
    QReg,
    Word,
    adjoint,
    circuit,
    classical,
    hybrid_entry,
    local,
    repeat,
)
from oracq.infrastructure.estimate import (
    OracleCall,
    ResourceEstimate,
    RotationCounts,
    estimate_resources,
)
from oracq.infrastructure.execution import RegisterState, simulate
from oracq.infrastructure.hybrid import HybridBranch, HybridResult, sample_hybrid, simulate_hybrid
from oracq.infrastructure.ir import (
    HYBRID_VERSION,
    QRAM,
    VERSION,
    Adjoint,
    Bits,
    Call,
    Classical,
    Control,
    If,
    Load,
    Measure,
    Module,
    Primitive,
    Program,
    Rational,
    Ref,
    Register,
    RegType,
    Repeat,
    Resource,
    Sample,
    SInt,
    Span,
    Store,
    UInt,
    ValidationError,
    fuse,
)
from oracq.infrastructure.linking import (
    Binding,
    BindingError,
    BindingReport,
    BindingResult,
    OracleRequirement,
    bind,
    bind_with_report,
    capabilities,
    unresolved,
)
from oracq.infrastructure.mathfunc import (
    CompiledFunction,
    FunctionCompileError,
    Index,
    MathConfig,
    MathProgram,
    compile_function,
    lower_math_ir,
)
from oracq.infrastructure.native import DynamicCppFactory, NativeRegistry
from oracq.infrastructure.optimization import OptimizationResult, optimize
from oracq.infrastructure.qmem import QMem, QPtr
from oracq.infrastructure.qram_compile import compile_qram
from oracq.infrastructure.qram_schema import (
    RegisteredQRAM,
    dump_qram_yaml,
    load_qram_yaml,
    register_qram,
)
from oracq.infrastructure.serialization import dumps, loads
from oracq.infrastructure.validation import validate
from oracq.infrastructure.verification import CompilerVerifier, VerificationReport
from oracq.infrastructure.verifier import verifier_program

from ._compat import install as _install_compatibility

__all__ = [
    "HYBRID_VERSION",
    "VERSION",
    "Adjoint",
    "Bits",
    "BlockEncoding",
    "StateOracle",
    "StatePreparation",
    "XorDatabase",
    "Builder",
    "Call",
    "Classical",
    "CompilerVerifier",
    "OptimizationResult",
    "optimize",
    "VerificationReport",
    "Control",
    "Generator",
    "HybridBranch",
    "HybridResult",
    "If",
    "Load",
    "Measure",
    "Module",
    "Operation",
    "OriginIRArtifact",
    "QMem",
    "QPtr",
    "ResourceEstimate",
    "StrictArtifact",
    "Primitive",
    "Program",
    "QRAM",
    "Rational",
    "Ref",
    "Register",
    "RegisterState",
    "RegType",
    "Repeat",
    "Resource",
    "SInt",
    "Sample",
    "Span",
    "Store",
    "UInt",
    "ValidationError",
    "block_encoding",
    "dump_qram_yaml",
    "dumps",
    "estimate_resources",
    "export_originir",
    "export_strict",
    "fuse",
    "identity",
    "linear_combination",
    "load_qram_yaml",
    "loads",
    "pauli_x",
    "product",
    "quantikz",
    "run_originir",
    "run_pysparq",
    "run_pysparq_rir",
    "sample_hybrid",
    "scale",
    "simulate",
    "simulate_hybrid",
    "validate",
    "zero",
]


__all__ += [
    "Circuit",
    "Memory",
    "QReg",
    "Word",
    "adjoint",
    "circuit",
    "classical",
    "hybrid_entry",
    "local",
    "repeat",
]

__all__ += ["Binding", "OracleRequirement", "bind", "capabilities", "declare", "unresolved"]
__all__ += ["BindingError", "BindingReport", "BindingResult", "bind_with_report", "OracleCall", "RotationCounts"]


__all__ += [
    "FixedFormat",
    "UnsignedSumCost",
    "unsigned_sum",
    "arithmetic_native_registry",
    "fixed_arithmetic",
    "export_toffoli_u3_cz",
    "DynamicCppFactory",
    "NativeRegistry",
]

__all__ += [
    "CompiledFunction",
    "FunctionCompileError",
    "Index",
    "MathConfig",
    "MathProgram",
    "compile_function",
    "lower_math_ir",
]

__all__ += [
    "BlockSystem",
    "LinearSystem",
    "QLSSProtocol",
    "SolveResult",
    "SparseSystem",
    "SpectralPromise",
]

__all__ += [
    "AlgorithmContract",
    "ResolvedInputs",
    "QLSSSolver",
    "QODESolver",
    "ContractError",
    "ContractIssue",
    "ContractReport",
    "InputRequirement",
    "OracleCapabilities",
    "OracleSpec",
    "ProtocolContract",
    "describe_oracle",
    "QODEProblem",
    "QODEProtocol",
]


__all__ += ["QMatrix", "QVector"]


__all__ += [
    "KPRecommendationConfig",
    "RecommendationResult",
    "kp_recommendation",
    "sigma_from_phase",
]

__all__ += ["requires"]

__all__ += [
    "GeneratorInput", "LinearODEMethod", "MatrixInput", "ODECircuit", "ODEConfig",
    "ODELayout", "ODEMethod", "ODEProblem", "ODEResult", "ODESolveInstance",
    "OracleGeneratorInput", "PreparedGenerator", "PreparedODE", "QRAMMatrixConfig",
    "QRAMMatrixInput", "qode_solve",
    "ArrayInput", "InitialInput", "InitialLayout", "OracleInput", "PDECircuit",
    "PDEGrid", "PDEMethod", "PDEProblem", "PDEResult", "PDESolveInstance",
    "PreparedInitial", "PreparedPDE", "QHAMConfig", "QHAMMethod", "QRAMInput",
    "QRAMInputConfig", "RegisteredQRAM", "UniformGrid1D", "UniformInput",
    "UnstructuredGrid", "UnstructuredGridConfig", "qpde_solve", "register_qram",
]


_install_compatibility()
del _install_compatibility


__all__ += [
    "compile_qram",
    "EvolutionProblem",
    "FieldOracleInput",
    "Boundary",
    "CartesianGridND",
    "SpatialMesh",
    "CSR",
    "SparseGraphMesh",
    "UnitaryView",
    "ContractManifest",
    "Evidence",
    "EvidenceTier",
    "ExactConstant",
    "restore_view",
    "BlockEncodingContract",
    "StatePrepContract",
    "ReversibleOracle",
    "ReversibleOracleContract",
    "UnitaryContract",
    "MemoryBankContract",
    "ErrorBudget",
    "SolverPlan",
    "compare_evolution_plans",
    "ReadoutPlan",
    "segmented_hamiltonian",
    "make_qsvt_qlss",
    "NewtonFunction",
    "NewtonPatch",
    "NewtonStep",
    "NewtonTree",
    "newton_linear_step",
    "verifier_program",
]
