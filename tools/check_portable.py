"""Compare the portable adapters on all columns of a three-wire circuit."""

from __future__ import annotations

from oracq import Bits, Builder, simulate
from oracq.infrastructure.backends.portable import openqasm3, to_qrisp, to_qualtran


def main() -> None:
    """Use the optional portable dependencies and compare full complex amplitudes."""
    import numpy as np
    from openqasm3 import parse

    b = Builder("Portable", {"q": Bits(3)})
    q = b["q"]
    b.h(q[0])
    b.xor(q[0], q[1])
    with b.control(q[:2]):
        b.x(q[2])
    with b.control(q[2], 0):
        b.x(q[1])
    b.z(q[1])
    program = b.finish().program()
    parse(openqasm3(program))
    print("OpenQASM 3 parsed successfully", flush=True)
    expected = np.zeros((8, 8), dtype=complex)
    for column in range(8):
        for (row,), amplitude in simulate(program, initial={"q": column}).amplitudes.items():
            expected[row, column] = amplitude
    # Qualtran and Qrisp present q0 as the high bit in their matrix interface.
    bits = [int(f"{i:03b}"[::-1], 2) for i in range(8)]
    for name, matrix in (
        ("Qualtran", to_qualtran(program).tensor_contract()),
        ("Qrisp", to_qrisp(program).get_unitary()),
    ):
        actual = np.asarray(matrix, dtype=complex)[np.ix_(bits, bits)]
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
        print(name, "agrees on every matrix element", flush=True)


if __name__ == "__main__":
    main()
