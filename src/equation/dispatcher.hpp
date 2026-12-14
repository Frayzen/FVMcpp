template <int I, typename... Nodes>
KOKKOS_INLINE_FUNCTION void dispatch_impl(int opcode, DeviceContext &ctx,
                                          const Instruction &instruction,
                                          TypeList<Nodes...>) {
  if constexpr (I < sizeof...(Nodes)) {
    using Node = TypeAt<I, TypeList<Nodes...>>;

    if (opcode == I) {
      Node::evaluate(ctx, instruction);
      return;
    }

    dispatch_impl<I + 1>(opcode, ctx, instruction, TypeList<Nodes...>{});
  }
}
