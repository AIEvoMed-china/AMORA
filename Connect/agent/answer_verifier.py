"""Answer comparison utilities used only during explicit answer-key review."""

from __future__ import annotations

import ast
import math
import re
from typing import Any, Dict, Optional, Tuple


def _numeric(value: Any) -> Optional[Tuple[float, bool]]:
    text = str(value or "").strip().replace(",", "")
    is_percent = text.endswith("%")
    if is_percent:
        text = text[:-1].strip()
    try:
        return float(text), is_percent
    except ValueError:
        return None


def _interval(value: Any) -> Optional[Tuple[float, float]]:
    text = str(value or "").strip().replace("\u2013", ",").replace("\u2014", ",")
    # A bare comma followed by exactly three digits is normally a thousands
    # separator (for example 19,159), not a two-value interval. Explicit
    # ranges remain supported through parentheses/brackets or non-grouped
    # comma pairs such as "0.1,0.2".
    if re.fullmatch(r"[-+]?\d{1,3}(?:,\d{3})+", text):
        return None
    match = re.fullmatch(r"[\[(]?\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*[\])]?$", text)
    if not match:
        return None
    try:
        return float(match.group(1)), float(match.group(2))
    except ValueError:
        return None


def _inequality(value: Any) -> Optional[Tuple[str, float]]:
    text = str(value or "").strip().casefold().replace("\u2264", "<=").replace("\u2265", ">=")
    match = re.search(r"(?:p\s*)?(<=|>=|<|>)\s*([-+0-9.eE]+)", text)
    if not match:
        return None
    try:
        return match.group(1), float(match.group(2))
    except ValueError:
        return None


def _rounding_tolerance(value: Any) -> float:
    text = str(value or "").strip().replace(",", "").rstrip("%")
    match = re.fullmatch(r"[-+]?(\d+)(?:\.(\d+))?(?:[eE]([-+]?\d+))?", text)
    if not match:
        return 0.0
    decimals = len(match.group(2) or "")
    exponent = int(match.group(3) or 0)
    if not decimals and not match.group(3):
        return 0.0
    return 0.5 * (10.0 ** (exponent - decimals))


def _sequence(value: Any) -> Optional[list[Any]]:
    text = str(value or "").strip()
    if not (text.startswith("[") and text.endswith("]")):
        return None
    try:
        parsed = ast.literal_eval(text)
    except (SyntaxError, ValueError):
        return None
    return list(parsed) if isinstance(parsed, (list, tuple, set)) else None


def compare_answers(
    predicted: Any,
    expected: Any,
    *,
    relative_tolerance: float = 1e-6,
    absolute_tolerance: float = 1e-12,
) -> Dict[str, Any]:
    """Compare text, numbers, percentages, scientific notation, and ranges."""

    predicted_text = str(predicted or "").strip()
    expected_text = str(expected or "").strip()
    expected_options = _sequence(expected_text)
    if expected_options is not None:
        comparisons = [
            compare_answers(
                predicted_text,
                option,
                relative_tolerance=relative_tolerance,
                absolute_tolerance=absolute_tolerance,
            )
            for option in expected_options
        ]
        return {
            "matched": any(item["matched"] for item in comparisons),
            "comparison": "any_expected_option",
            "difference": None,
        }

    expected_range = _interval(expected_text)
    predicted_range = _interval(predicted_text)
    predicted_number = _numeric(predicted_text)
    expected_number = _numeric(expected_text)
    expected_inequality = _inequality(expected_text)
    if expected_inequality and predicted_number:
        operator, boundary = expected_inequality
        value = predicted_number[0]
        matched = {
            "<": value < boundary,
            "<=": value <= boundary,
            ">": value > boundary,
            ">=": value >= boundary,
        }[operator]
        return {"matched": matched, "comparison": "numeric_inequality", "difference": None}
    if expected_range and predicted_range:
        expected_low, expected_high = sorted(expected_range)
        predicted_low, predicted_high = sorted(predicted_range)
        matched = expected_low <= predicted_low <= predicted_high <= expected_high
        return {"matched": matched, "comparison": "interval_containment", "difference": None}
    if expected_range and predicted_number:
        value = predicted_number[0]
        matched = min(expected_range) <= value <= max(expected_range)
        return {"matched": matched, "comparison": "numeric_interval", "difference": None}
    if predicted_number and expected_number and predicted_number[1] == expected_number[1]:
        difference = abs(predicted_number[0] - expected_number[0])
        inferred_absolute_tolerance = max(float(absolute_tolerance), _rounding_tolerance(expected_text))
        if predicted_number[0] != 0.0 and expected_number[0] != 0.0:
            # A fixed 1e-12 tolerance would make all very small p-values equal.
            inferred_absolute_tolerance = _rounding_tolerance(expected_text)
        matched = math.isclose(
            predicted_number[0], expected_number[0],
            rel_tol=float(relative_tolerance), abs_tol=inferred_absolute_tolerance,
        )
        return {"matched": matched, "comparison": "numeric", "difference": difference}

    # Accept a numeric-only prediction when expected prose starts with the same
    # rounded value, for example "4.81-fold increase in tumor".
    expected_prefix = re.match(
        r"^\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)(%?)",
        expected_text,
    )
    if predicted_number and expected_prefix:
        prefix_number = _numeric(expected_prefix.group(1) + expected_prefix.group(2))
        if prefix_number and prefix_number[1] == predicted_number[1]:
            tolerance = _rounding_tolerance(expected_prefix.group(1))
            matched = math.isclose(
                predicted_number[0], prefix_number[0],
                rel_tol=relative_tolerance, abs_tol=tolerance,
            )
            return {
                "matched": matched,
                "comparison": "numeric_prefix",
                "difference": abs(predicted_number[0] - prefix_number[0]),
            }

    # Expected answers sometimes express an approximate odds ratio inside a
    # short interpretation, e.g. "No significant interaction (OR≈1.0)".
    # Compare that explicit approximate quantity without requiring the solver
    # to reproduce the prose verbatim. The 2% band applies only when the key
    # itself uses an approximation marker.
    approximate_or = re.search(
        r"(?:\bor\b|odds\s+ratio)\s*(?:[=:]≈?|≈|~)\s*"
        r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)",
        expected_text,
        flags=re.IGNORECASE,
    )
    if predicted_number and approximate_or and not predicted_number[1]:
        reference = float(approximate_or.group(1))
        difference = abs(predicted_number[0] - reference)
        matched = math.isclose(
            predicted_number[0], reference,
            rel_tol=max(float(relative_tolerance), 0.02),
            abs_tol=max(float(absolute_tolerance), _rounding_tolerance(approximate_or.group(1))),
        )
        return {
            "matched": matched,
            "comparison": "approximate_odds_ratio_in_text",
            "difference": difference,
        }

    normalized_predicted = re.sub(r"\s+", " ", predicted_text).casefold()
    normalized_expected = re.sub(r"\s+", " ", expected_text).casefold()
    return {
        "matched": normalized_predicted == normalized_expected,
        "comparison": "normalized_text",
        "difference": None,
    }
