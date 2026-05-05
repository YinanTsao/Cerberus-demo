# Eviction baseline for CERBERUS comparison.
# Identical to the original scheduler except that when resources are scarce,
# instead of graceful degradation the lowest-priority application group is
# fully evicted (removed from scheduling) to free resources for higher-priority
# ones.  The process repeats until a feasible solution is found or all
# degradable applications have been evicted.
import argparse
import math
import random
from gurobipy import Model, GRB
import scipy.optimize as spo
import os
import sys
import time
import itertools
import json
from decimal import Decimal, getcontext


# ---------------------------------------------------------------------------
# Queueing model  (unchanged from CERBERUS)
# ---------------------------------------------------------------------------

def waitingTimeDistr(t, lm, service_rate):
    mu = service_rate
    if lm >= mu:
        return 0.0
    if lm <= 0:
        return 1.0

    getcontext().prec = 80
    s = Decimal(0)
    dlm = Decimal(lm)
    dmu = Decimal(mu)
    dt = Decimal(t)
    for i in range(int(t * mu) + 1):
        di = Decimal(i)
        t1 = di / dmu - dt
        f1 = Decimal.exp(-dlm * t1)
        f2 = t1 ** di
        f3 = dlm ** di
        f4 = math.factorial(i)
        s = s + f1 * f2 * f3 / f4
    return float((Decimal(1) - dlm / dmu) * s)


# ---------------------------------------------------------------------------
# Optimization model  (unchanged from CERBERUS)
# ---------------------------------------------------------------------------

def initialize_model(sites, pricing, opti_pref, applications, capacities, theta):
    model = Model("Multi-LASSY-Eviction")

    x = {}
    y = {}
    y_site = model.addVars(sites, vtype=GRB.BINARY, name="y_site")
    u = {}
    rtt = {}
    arrivalRateFromUserToSite = {}
    instances_per_app_site = {}
    instance_arrival_rate = {}
    lambdaLimits = {}

    M = 1e6

    for app, app_data in applications.items():
        users = app_data["users"]
        request_rates = app_data["request_rates"]
        latency_site_user = {
            (i, j): app_data["latency_site_user"][f"('{i}', '{j}')"]
            for i in sites for j in users
        }
        service_rate = app_data["service_rate"]
        slo = app_data["slo"]

        x[app] = model.addVars(sites, users, vtype=GRB.BINARY, name=f"x_{app}")
        y[app] = model.addVars(sites, vtype=GRB.BINARY, name=f"y_{app}")
        u[app] = model.addVars(sites, vtype=GRB.INTEGER, name=f"u_{app}")
        arrivalRateFromUserToSite[app] = model.addVars(
            sites, users, vtype=GRB.CONTINUOUS, name=f"arrivalRateFromUserToSite_{app}"
        )
        rtt[app] = model.addVars(sites, users, lb=-M, vtype=GRB.CONTINUOUS, name=f"rtt_{app}")
        instance_arrival_rate[app] = model.addVars(
            sites, vtype=GRB.CONTINUOUS, name=f"utilization_{app}"
        )
        instances_per_app_site[app] = model.addVars(
            sites, vtype=GRB.INTEGER, name=f"instances_{app}"
        )

        model.addConstrs(
            (x[app].sum('*', j) == 1 for j in users), name=f"assignToOne_{app}"
        )
        model.addConstrs(
            (x[app][i, j] <= y[app][i] for i in sites for j in users),
            name=f"linkToOpen_{app}"
        )
        model.addConstrs(
            (arrivalRateFromUserToSite[app][i, j] == x[app][i, j] * request_rates[j]
             for i in sites for j in users),
            name=f"user_site_arrival_rate_{app}"
        )
        model.addConstrs(
            (instance_arrival_rate[app][i] * instances_per_app_site[app][i]
             == arrivalRateFromUserToSite[app].sum(i, '*') for i in sites),
            name=f"instance_arrival_rate_{app}"
        )
        model.addConstrs(
            (u[app][i] == x[app].sum(i, '*') for i in sites),
            name=f"numUsers_{app}"
        )
        model.addConstrs(
            (instances_per_app_site[app][i] >= y[app][i] for i in sites),
            name=f"atLeastOneInstanceIfOpen_{app}"
        )

        lambdaLimits[app] = {
            i: {
                j: spo.brentq(
                    lambda lm: waitingTimeDistr(
                        slo - latency_site_user[i, j] - 1 / service_rate, lm, service_rate
                    ) - theta,
                    0.0, service_rate
                )
                for j in users
            }
            for i in sites
        }

        for j in users:
            for i in sites:
                model.addConstr(
                    x[app][i, j] * instance_arrival_rate[app][i] <= lambdaLimits[app][i][j],
                    name=f"lambdaMax_{app}_{i}_{j}"
                )

    model.addConstrs(
        (sum(instances_per_app_site[app][i] * applications[app]["slots"]
             for app in applications) <= capacities[i]
         for i in sites),
        name="capacity"
    )

    for i in sites:
        for app in applications:
            model.addConstr(y[app][i] <= y_site[i], name=f"link_{app}_{i}")

    if opti_pref == 1:
        model.setObjective(sum(y_site[i] for i in sites), GRB.MINIMIZE)
    elif opti_pref == 2:
        model.setObjective(
            sum(instances_per_app_site[app][i] * applications[app]["slots"]
                for app in applications for i in sites),
            GRB.MINIMIZE
        )
    elif opti_pref == 3:
        model.setObjective(
            sum(instances_per_app_site[app][i] * applications[app]["slots"] * pricing[i]
                for app in applications for i in sites),
            GRB.MINIMIZE
        )
    else:
        print("No optimization preference selected.")
        sys.exit(1)

    return model, x, y, u, instance_arrival_rate, instances_per_app_site


def run_optimization(model):
    model.Params.OutputFlag = 0
    model.optimize()


# ---------------------------------------------------------------------------
# Heuristic permutation search  (unchanged from CERBERUS)
# ---------------------------------------------------------------------------

def find_best_app_permutation(sites, capacities, pricing, opti_pref, applications, theta, pi=None):
    if opti_pref == 1:
        min_objval_permutations = len(sites)
    elif opti_pref == 2:
        min_objval_permutations = sum(capacities.values())
    else:
        min_objval_permutations = sum(capacities[i] * pricing[i] for i in sites)

    apps_permutations = list(itertools.permutations(applications.keys()))
    if pi and len(apps_permutations) > pi:
        apps_permutations = random.sample(apps_permutations, pi)

    ordering_apps_final = None
    start_time = time.time()

    for apps_permutation in apps_permutations:
        remaining_capacities = capacities.copy()
        objval_each_permutation = 0

        for app in apps_permutation:
            single_app = {app: applications[app]}
            model, _, _, _, _, instances_per_app_site = initialize_model(
                sites, pricing, opti_pref, single_app, remaining_capacities, theta
            )
            run_optimization(model)

            if model.status == GRB.OPTIMAL:
                objval_each_permutation += model.objVal
                for i in sites:
                    remaining_capacities[i] -= (
                        instances_per_app_site[app][i].X * applications[app]["slots"]
                    )
            else:
                objval_each_permutation = float("inf")
                break

        if objval_each_permutation <= min_objval_permutations:
            min_objval_permutations = objval_each_permutation
            ordering_apps_final = apps_permutation

    elapsed_time = time.time() - start_time
    return ordering_apps_final, elapsed_time


# ---------------------------------------------------------------------------
# Eviction policy  (replaces iterative_slt from CERBERUS)
#
# When no feasible solution can be found, all applications at the lowest
# remaining priority level are evicted entirely (removed from the active
# application set).  The scheduler then retries with the reduced set.
# This repeats until a solution is found or no degradable applications remain.
# ---------------------------------------------------------------------------

def evict_lowest_priority(applications_full, sites, capacities, pricing, opti_pref, theta):
    """
    Evicts applications one by one in order of increasing criticality until a
    feasible placement is found.

    Priority convention (mirrors CERBERUS and the input JSON):
        lower priority_group number  →  higher criticality
        e.g. group 1 is the most critical and is NEVER evicted.

    Within a priority group, applications are evicted in descending order of
    slot demand (most resource-hungry first), so that each eviction step frees
    the maximum possible capacity.

    Returns
    -------
    ordering   : best app permutation found, or None
    evicted    : ordered list of evicted application names
    active_apps: application dict that yielded a feasible solution
    """
    # Build priority groups.
    priority_groups = {}
    for app, app_data in applications_full.items():
        p = app_data["priority_group"]
        priority_groups.setdefault(p, []).append(app)

    # Lower number = higher priority → protect group with the smallest number.
    highest_priority = min(priority_groups.keys())

    # Eviction order: highest group number first (least critical), then descending.
    eviction_priority_order = sorted(
        [p for p in priority_groups.keys() if p != highest_priority],
        reverse=True  # start from least critical group
    )

    # Within each group, sort apps by slot demand descending (free most capacity first).
    eviction_order = []
    for p in eviction_priority_order:
        apps_in_group = sorted(
            priority_groups[p],
            key=lambda a: applications_full[a]["slots"],
            reverse=True
        )
        eviction_order.extend(apps_in_group)

    active_apps = {app: data for app, data in applications_full.items()}
    evicted = []

    for app in eviction_order:
        print(f"== Eviction: removing '{app}' "
              f"(priority_group={applications_full[app]['priority_group']}, "
              f"slots={applications_full[app]['slots']}) ==")
        del active_apps[app]
        evicted.append(app)

        if not active_apps:
            print("== All degradable applications evicted; no feasible solution possible. ==")
            return None, evicted, {}

        ordering, _ = find_best_app_permutation(
            sites, capacities, pricing, opti_pref, active_apps, theta, pi=None
        )

        if ordering is not None:
            print(f"== Feasible solution found after evicting: {evicted} ==")
            return ordering, evicted, active_apps

    return None, evicted, active_apps


# ---------------------------------------------------------------------------
# Output helpers  (unchanged from CERBERUS)
# ---------------------------------------------------------------------------

def update_universal_placement_plan(universal_placement_plan, sites, applications, x, y, instances_per_app_site):
    for i in sites:
        for app in applications:
            if y[app][i].X > 0.5:
                app_info = {
                    "app": app,
                    "instances": math.ceil(instances_per_app_site[app][i].X),
                    "users": []
                }
                for j in applications[app]["users"]:
                    if x[app][i, j].X > 0.5:
                        app_info["users"].append({
                            "user": j,
                            "request_rate": applications[app]["request_rates"][j]
                        })
                universal_placement_plan["sites"][i]["applications"].append(app_info)


def convert_universal_placement_plan(universal_placement_plan):
    return {
        "sites": [
            {"site": site, "applications": site_data["applications"]}
            for site, site_data in universal_placement_plan["sites"].items()
        ]
    }


def placement_plan_json(universal_placement_plan, exp_round_index):
    final_placement_plan = convert_universal_placement_plan(universal_placement_plan)
    fname = f"placement_plan_eviction_r{exp_round_index}.json"
    with open(fname, "w") as json_file:
        json.dump(final_placement_plan, json_file, indent=4)
    print(f"Placement plan saved to {fname}")


def print_results(sites, applications, x, y, u, instance_arrival_rate, instances_per_app_site, theta):
    print("=" * 100)
    for i in sites:
        if all(y[app][i].X < 0.5 for app in applications):
            print(f"Site {i} is closed.")
        for app, app_data in applications.items():
            if y[app][i].X > 0.5:
                service_rate = app_data["service_rate"]
                slo = app_data["slo"]
                users = app_data["users"]
                latency_site_user = {
                    (i, j): app_data["latency_site_user"][f"('{i}', '{j}')"] for j in users
                }
                rho = instance_arrival_rate[app][i].X / service_rate
                print("-" * 100)
                print(
                    f"Site {i} | App: {app} | Instances: {math.ceil(instances_per_app_site[app][i].X)} "
                    f"| Users: {int(u[app][i].X)}"
                )
                print(
                    f"  Arrival rate: {instance_arrival_rate[app][i].X:.5f} "
                    f"| Utilization: {rho:.5f} | SLO: {slo} ms"
                )
                for j in users:
                    if x[app][i, j].X > 0.5:
                        rtt_value = (
                            latency_site_user[i, j]
                            + 1 / service_rate
                            + rho / (2 * service_rate * (1 - rho))
                        )
                        perc = spo.brentq(
                            lambda t: waitingTimeDistr(
                                t - latency_site_user[i, j] - 1 / service_rate,
                                instance_arrival_rate[app][i].X,
                                service_rate
                            ) - theta,
                            0, slo + 1
                        )
                        print(f"  User {j}: mean RTT {rtt_value:.2f} ms | P99 RTT {perc:.2f} ms")
    print("=" * 100)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description='Run the eviction-baseline scheduler.')
    parser.add_argument('--round', type=int, required=True, help='Round index for output JSON.')
    parser.add_argument('--input', type=str, required=True, help='Path to the input JSON configuration file.')
    args = parser.parse_args()
    exp_round_index = args.round

    with open(args.input, 'r') as f:
        data = json.load(f)

    sites = data["sites"]
    capacities = data["capacities"]
    pricing = data["pricing"]
    opti_pref = data["opti_pref"]
    applications = data["applications"]
    theta = 0.99

    pi = int(math.factorial(len(applications)))
    starting_time = time.time()

    universal_placement_plan = {
        "sites": {site: {"site": site, "applications": []} for site in sites}
    }

    print("==== Evaluating permutations with initial SLOs ====")
    ordering_apps_final, time_permutations = find_best_app_permutation(
        sites, capacities, pricing, opti_pref, applications, theta, pi
    )

    evicted = []
    active_apps = applications

    if ordering_apps_final is not None:
        print("==== Feasible placement found — no eviction needed ====")
    else:
        print("==== No feasible solution found — invoking eviction policy ====")
        ordering_apps_final, evicted, active_apps = evict_lowest_priority(
            applications, sites, capacities, pricing, opti_pref, theta
        )
        if ordering_apps_final is None:
            print("==== No feasible solution found even after full eviction. Exiting. ====")
            sys.exit(1)

    ending_time = time.time()

    objval_min = 0
    remaining_capacities = capacities.copy()

    for app in ordering_apps_final:
        single_app_dict = {app: active_apps[app]}
        model, x, y, u, instance_arrival_rate, instances_per_app_site = initialize_model(
            sites, pricing, opti_pref, single_app_dict, remaining_capacities, theta
        )
        run_optimization(model)

        if model.status == GRB.OPTIMAL:
            print_results(
                sites, single_app_dict, x, y, u,
                instance_arrival_rate, instances_per_app_site, theta
            )
            objval_min += model.objVal
            for i in sites:
                remaining_capacities[i] -= sum(
                    instances_per_app_site[app][i].X * active_apps[app]["slots"]
                    for app in single_app_dict
                )
            update_universal_placement_plan(
                universal_placement_plan, sites, single_app_dict, x, y, instances_per_app_site
            )
        else:
            print(f"No optimal solution found for app {app} in permutation {ordering_apps_final}.")
            break

    print("=" * 100)
    print(f"Evaluated {pi} permutations in {time_permutations:.2f} s")
    if not evicted:
        print("No eviction needed.")
    else:
        print(f"Evicted applications (service unavailable): {evicted}")
        print(f"Surviving applications: {list(active_apps.keys())}")
    print(f"Best permutation: {ordering_apps_final} | Objective value: {objval_min}")
    print(f"Total wall time: {ending_time - starting_time:.2f} s")
    print("=" * 100)

    placement_plan_json(universal_placement_plan, exp_round_index)


if __name__ == "__main__":
    main()