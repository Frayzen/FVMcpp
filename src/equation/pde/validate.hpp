#pragma once

#include "equation/ast/ast.hpp"
#include "equation/ast/item_ref.hpp"

/*
 * Check what the type system cannot, on the AST as written by the user. Throws
 * std::invalid_argument when the equation cannot be assembled.
 */
void validateEquation(const ASTPtr &ast, const IndexRef &rootIndex);

// Whether an unknown appears anywhere in the AST
bool containsUnknown(const ASTPtr &ast);
