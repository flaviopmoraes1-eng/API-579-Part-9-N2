from PROJETO_API.model import evaluate_equation


def test_evaluate_simple():
    eq = "t = 1.0 * sigma**(-2)"
    v = evaluate_equation(eq, {"sigma": 100.0})
    assert v > 0
