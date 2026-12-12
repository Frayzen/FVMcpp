#pragma once

#define NodeList                                                               \
  X(Invalid, -1)                                                               \
  X(NewRow, 0)                                                                 \
  X(Scalar, 0)                                                                 \
  X(Mul, 2)                                                                    \
  X(Contribute, 1)                                                             \
  X(Plus, 2)                                                                   \
  X(SumBegin, 0)                                                               \
  X(SumEnd, 2)                                                                 \
  X(Unknown, 0)                                                                \
  X(Sin, 1)                                                                    \
  X(Cos, 1)                                                                    \
  X(MeshVolume, 0)                                                             \
  X(MeshNormal, 0)                                                             \
  X(MeshDistance, 0)                                                           \
  X(MeshPosition, 0)                                                           \
  X(Inverse, 1)                                                                \
  X(Field, 0)
