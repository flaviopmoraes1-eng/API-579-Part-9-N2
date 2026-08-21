from sympy import sympify

def evaluate_equation(eq_text: str, variables: dict):
    """Try to evaluate a simple equation string using sympy.

    Example: 't = A*exp(-Q/(R*T))/sigma**n' -> we will take RHS after '='
    and evaluate with provided variables.
    """
    if '=' in eq_text:
        lhs, rhs = eq_text.split('=', 1)
    else:
        rhs = eq_text
    expr = sympify(rhs, evaluate=True)
    return float(expr.subs(variables))
