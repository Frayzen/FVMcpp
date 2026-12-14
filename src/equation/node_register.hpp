#pragma once

#include <concepts>
template <typename T>
concept NodeType =
    requires(/*
                Here define the variables in the methods
                */) {
      { T::arity() } -> std::same_as<int>;

      // Define the values known at compile time here
      requires(T::arity() >= 0);
    };

template <typename... Ts> struct NodeRegister {};

using AllNodes = NodeRegister<>;

template <typename T, typename List> struct RPNTypeId;
template <typename T, typename... Ts>
struct RPNTypeId<T, NodeRegister<T, Ts...>> : std::integral_constant<int, 0> {};
template <typename T, typename U, typename... Ts>
struct RPNTypeId<T, NodeRegister<U, Ts...>>
    : std::integral_constant<int,
                             1 + RPNTypeId<T, NodeRegister<Ts...>>::value> {};
