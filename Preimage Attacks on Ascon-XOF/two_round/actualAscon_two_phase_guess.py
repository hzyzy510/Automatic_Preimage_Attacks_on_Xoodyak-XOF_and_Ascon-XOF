import argparse
from pathlib import Path

def variable_1(m,R):
    X = []
    for r in range(R):
        X.append(m.addVar(vtype=GRB.BINARY))
    return X


def add_phase_matching(model, support, required, selected, name):
    """Require distinct selected equations for the phase's unknown bits.

    Formal support matching is necessary, but not sufficient, for full rank
    after assigning the guessed values.
    """
    edges = [(i, j) for j, indices in enumerate(support) for i in indices if i < 63]
    matching = model.addVars(edges, vtype=GRB.BINARY, name=name)
    outputs_of_bit = [[j for j, indices in enumerate(support) if i in indices]
                      for i in range(63)]
    for i in range(63):
        model.addConstr(gp.quicksum(matching[i, j] for j in outputs_of_bit[i]) == required[i],
                        name=f"{name}_variable_{i}")
    for j, indices in enumerate(support):
        model.addConstr(gp.quicksum(matching[i, j] for i in indices if i < 63) <= selected[j],
                        name=f"{name}_equation_{j}")
    return matching


def check_matching(matching, unknowns, equations, support):
    pairs = [(i, j) for (i, j), var in matching.items() if var.X > 0.5]
    assert len(pairs) == len(unknowns)
    assert {i for i, j in pairs} == set(unknowns)
    assert len({j for i, j in pairs}) == len(pairs)
    assert all(j in equations and i in support[j] for i, j in pairs)
    return sorted(pairs)


def check_one(x1, y2, expressions):
    known = set(x1) | {63}
    result = [["var" + str(j)] + sorted(set(get_x(expressions[j])) - known)
              for j in y2]
    print(result)
    return result


def check_free(x1, y2, expressions):
    present = {i for j in y2 for i in get_x(expressions[j])}
    missing = sorted(set(range(63)) - set(x1) - present)
    print("Unknown bits absent from selected equations:", missing)
    return missing
def get_x(expression):

    t1 = expression.split("+")
    t2 = []#项
    for i in t1:
        t2.append(i)
    x_anf = []  # 每一项对应的变量
    for i in t2:
        for x in range(64):
            if "[" + str(x) + "][0]" in i:
                if x not in x_anf:
                    x_anf.append(x)

    return x_anf
def get_x_time(expression):

    t1 = expression.split("+")
    t2 = []#大于一次的项
    for i in t1:
        if "*" in i:
            if count_char(i, "x") >= 1:
                t2.append(i)

    x_time = []  # 每一项对应的变量
    for i in t2:
        t = []
        for x in range(64):
            if "[" + str(x) + "][0]" in i:
                t.append([x, 1])
        x_time.append(t)
    return x_time

def count_char(string, char):
    count = 0
    for c in string:
        if c == char:
            count += 1
    return count

parser = argparse.ArgumentParser(description="Two-phase search using actual per-bit ANFs.")
parser.add_argument('--check-only', action='store_true', help='Check actual dependencies without a solver.')
parser.add_argument('--time-limit', type=float, default=60, help='MILP time limit in seconds.')
args = parser.parse_args()

with Path(__file__).with_name('actual_output.txt').open('r', encoding='utf-8') as file:
    data=file.read()

expressions = data.strip().split('\n')
if len(expressions) != 64:
    raise ValueError("Expected 64 actual output expressions")
x_time=[]
x_anf=[]
for i in range(len(expressions)):
    x_time.append(get_x_time(expressions[i]))
    x_anf.append(get_x(expressions[i]))
# The input file has already substituted the fixed padding bit.
if any(63 in support for support in x_anf):
    raise ValueError("Substitute the fixed padding bit x[63][0] before modeling")
outputs_of = [[j for j in range(64) if i in x_anf[j]] for i in range(64)]
if args.check_only:
    for j, support in enumerate(x_anf):
        print("Output", j, "actual support:", sorted(support))
    print("Validated 64 per-output supports and reverse dependencies; x[63][0] is fixed.")
    raise SystemExit(0)

import gurobipy as gp
from gurobipy import GRB

result=[]
m=gp.Model("milp12")
m.Params.TimeLimit = args.time_limit
X=variable_1(m,64)
Y_multiple=variable_1(m, 64)#一开始被线性化的部分
X_multiple=variable_1(m, 64)#新的被线性求解求出来的变量加入线性化
Y=variable_1(m, 64)#最终被线性化的部分
for i in range(64):
    m.addConstr(X_multiple[i] + X[i] <= 1)
    m.addConstr(Y[i] >= Y_multiple[i])

m.addConstr(X[63] == 0)
m.addConstr(X_multiple[63] == 0)
for i in range(63):
    m.addConstr(gp.quicksum(Y_multiple[j] for j in outputs_of[i]) >= X_multiple[i])
    m.addConstr(gp.quicksum(Y[j] for j in outputs_of[i]) >= 1 - X[i] - X_multiple[i])

for x in range(64):
    support = x_anf[x]
    known = gp.quicksum(X[k] + X_multiple[k] for k in support)
    # Selected first-phase equations use only guessed or first-phase unknown bits.
    # Do not force a fully known (constant) output to be selected.
    m.addConstr(known >= len(support) * Y_multiple[x])
    m.addConstr(gp.quicksum(X_multiple[k] for k in support) >= Y_multiple[x],
                name=f"first_phase_nonconstant_{x}")
    # Y includes the first-phase outputs. Only newly selected outputs must
    # contain a variable still unknown in the second phase.
    m.addConstr(gp.quicksum(1 - X[k] - X_multiple[k] for k in support)
                >= Y[x] - Y_multiple[x],
                name=f"second_phase_nonconstant_{x}")
    for i in x_time[x]:
        tX=[]
        for j in i:
            tX.append(j[0])
        if len(tX)>=2:
            m.addConstr(gp.quicksum([X[k] for k in tX]) >= (len(tX) - 1) * Y_multiple[x])
            m.addConstr(gp.quicksum([X_multiple[k] + X[k] for k in tX]) >= (len(tX) - 1) * Y[x])
# These are counting constraints, not a certificate of full GF(2) rank.
m.addConstr(gp.quicksum(X_multiple[i] for i in range(63)) == gp.quicksum(Y_multiple))
m.addConstr(gp.quicksum(Y) + gp.quicksum(X[i] for i in range(63)) == 63)

first_matching = add_phase_matching(
    m, x_anf, X_multiple, Y_multiple, "first_matching")
second_matching = add_phase_matching(
    m, x_anf, [1 - X[i] - X_multiple[i] for i in range(63)],
    [Y[j] - Y_multiple[j] for j in range(64)], "second_matching")

m.setObjective(gp.quicksum(X), GRB.MINIMIZE)

m.optimize()
if m.SolCount == 0:
    raise SystemExit("No feasible candidate found; solver status: " + str(m.Status))
print("Candidate only: verify actual ranks and consistency after assigning guessed bits.")
print("Nonconstant constraints use formal supports; substitute guessed values to check for zero coefficient rows.")
print("Both phases require a complete support matching; this is not a full-rank certificate.")
print("Solver status:", m.Status, "objective bound:", m.ObjBound)

result.append([sum([X[i].X for i in range(64)]), sum([Y[i].X for i in range(64)])])
print("the number of guessed variables：",sum([X[i].X for i in range(64)]))
print("the number of linarized ouput bits：", sum([Y[i].X for i in range(64)]))
print(result)

tX=[]
tY_multiple=[]
tX_multiple=[]
tY=[]
for x in range(64):
    if X[x].X > 0.5:
        tX.append(x)
    if Y_multiple[x].X > 0.5:
        tY_multiple.append(x)
    if X_multiple[x].X > 0.5:
        tX_multiple.append(x)
    if Y[x].X > 0.5:
        tY.append(x)

print("gussed_var：", tX)
print("linearized_output：", tY_multiple)
print("new_var：", tX_multiple)
print("final_linearized_output：", tY)
check_one(tX, tY_multiple, expressions)
check_free(tX + tX_multiple, tY, expressions)
for j in tY_multiple:
    assert set(x_anf[j]) <= set(tX + tX_multiple)
    assert set(x_anf[j]) & set(tX_multiple)
remaining = set(range(63)) - set(tX + tX_multiple)
for j in set(tY) - set(tY_multiple):
    assert set(x_anf[j]) & remaining
print("First-phase matching (variable, output):",
      check_matching(first_matching, tX_multiple, set(tY_multiple), x_anf))
print("Second-phase matching (variable, output):",
      check_matching(second_matching, remaining, set(tY) - set(tY_multiple), x_anf))

