"""Build static and hybrid RIR using register, memory and classical word objects."""

from oracq import (
    QRAM,
    Bits,
    Circuit,
    FixedFormat,
    Memory,
    QReg,
    UInt,
    Word,
    adjoint,
    circuit,
    classical,
    fixed_arithmetic,
    hybrid_entry,
    local,
    repeat,
    simulate_hybrid,
    unsigned_sum,
)


@circuit(address=UInt(2), data=UInt(3), table=QRAM(2, 3))
def lookup_2_3(address: QReg, data: QReg, table: Memory) -> None:
    table.xor_into(address, data)


@circuit(a=UInt(2), d=UInt(3), memory=QRAM(2, 3))
def wrapped_lookup(a: QReg, d: QReg, memory: Memory) -> None:
    lookup_2_3(address=a, data=d, table=memory)


@circuit(address=UInt(2), data=UInt(3), values=QRAM(2, 3))
def demo(address: QReg, data: QReg, values: Memory) -> None:
    address.h()
    data[0].x()
    wrapped_lookup(address, data, values)


def conditional_sum(width: int, count: int) -> Circuit:
    """Call a static operation under a coherent guard, an adjoint and a repeat."""
    add = Circuit(unsigned_sum(width))

    @circuit(flag=Bits(1), a=UInt(width), b=UInt(width), out=UInt(width), carry=Bits(1))
    def accumulate(flag: QReg, a: QReg, b: QReg, out: QReg, carry: QReg) -> None:
        with flag.control(), repeat(count), adjoint():
            add(a, b, out=out, carry=carry)

    return accumulate


def dot_pair(width: int, *, expanded_sum: bool = False) -> Circuit:
    """Exact two-term unsigned fixed-point inner product on packed input words.

    Each vector holds two width-bit components, low component first. With f
    fractional bits, interpret the 2*width+1 output bits with 2*f fractional
    bits. The circuit keeps every product bit, so f never changes the gates.
    """
    multiply = Circuit(fixed_arithmetic("mul", FixedFormat(2 * width, 0, False)))
    add = Circuit(unsigned_sum(2 * width, expanded=expanded_sum))

    @circuit(
        f"inner_{width}_{int(expanded_sum)}",
        u=Bits(2 * width),
        v=Bits(2 * width),
        out=UInt(2 * width),
        carry=Bits(1),
    )
    def inner(u: QReg, v: QReg, out: QReg, carry: QReg) -> None:
        zeros_u = local("zeros_u", Bits(width))
        zeros_v = local("zeros_v", Bits(width))
        status = local("status", Bits(2))
        left = local("left", Bits(2 * width))
        right = local("right", Bits(2 * width))

        def products() -> None:
            multiply(u[:width].join(zeros_u), v[:width].join(zeros_v), out=left, status=status)
            multiply(u[width:].join(zeros_u), v[width:].join(zeros_v), out=right, status=status)

        products()
        add(left.reinterpret("uint"), right.reinterpret("uint"), out=out, carry=carry)
        with adjoint():
            products()

    return inner


@hybrid_entry(q=Bits(2))
def bell_feedback(q: QReg) -> tuple[Word, Word]:
    q[0].h()
    q[0].xor_into(q[1])
    record = q[0].measure("record", reset=True)
    with record.when():
        q[1].x()
    return record, q.measure("after")


@circuit(coins=Bits(2))
def pair(coins: QReg) -> None:
    coins.h()


@hybrid_entry(live=Bits(1))
def sampled_vote(live: QReg) -> tuple[Word, Word, Word]:
    threshold = classical("threshold", "add", 1, 1)
    live.h()
    hits = pair.sample("coins", "hits", shots=3, value=3)
    majority = classical("majority", "ge", hits, threshold)
    with majority.when():
        live.z()
    live.h()
    vote = live.measure("vote")
    correct = classical("correct", "eq", vote, majority)
    return hits, vote, correct


if __name__ == "__main__":
    print(demo.simulate({"values": [1, 2, 4, 7]}).amplitudes)
    controlled = conditional_sum(4, 3)
    print(controlled.simulate(initial={"flag": 1, "a": 15, "b": 2}).amplitudes)
    print(dot_pair(2).simulate(initial={"u": 15, "v": 15}).amplitudes)
    print(simulate_hybrid(bell_feedback).distribution())
    print(simulate_hybrid(sampled_vote).distribution())
