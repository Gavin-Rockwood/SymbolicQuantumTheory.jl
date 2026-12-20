struct QAlgebraRules
    required::Tuple
    constructor_rules::Tuple
    simplify_rules::Tuple
end
QAlgebraRules(; constructor_rules=(),simplify_rules=()) = QAlgebraRules((),Tuple(constructor_rules),Tuple(simplify_rules))
constructor_rules(a::QAlgebraRules)=a.constructor_rules
simplify_rules(a::QAlgebraRules)=a.simplify_rules
