import random

def random_consecutive_active_vars(n_vars=136, max_active=15):
    k = random.randint(11, max_active)
    start = random.randint(2, n_vars - k + 1)
    return range(start, start + k)

def generate_lp_instance(
    filename,
    n_vars=136,
    max_active=15,
    seed=None
):
    if seed is not None:
        random.seed(seed)

    active_vars = random_consecutive_active_vars(
        n_vars=n_vars,
        max_active=max_active
    )

    with open(filename, "w", encoding="ISO-8859-1") as f:
        # Header
        f.write("\\ENCODING=ISO-8859-1\n")
        f.write("\\Problem name: pricing\n\n")
        f.write("Minimize\n obj1: ")

        # Linear objective (all zeros)
        for i in range(1, n_vars + 1):
            f.write(f"+ 0 x{i} ")
            if i % 10 == 0:
                f.write("\n       ")

        # Quadratic part (coefficients entiers entre -10 et 10)
        f.write("+ [\n")
        for i in active_vars:
            qii = random.randint(-10, 10)
            sign = "+" if qii >= 0 else "-"
            f.write(f"       {sign} {abs(qii)} x{i} ^2\n")

            for j in active_vars:
                if j > i:
                    qij = random.randint(-10, 10)
                    sign = "+" if qij >= 0 else "-"
                    f.write(f"       {sign} {abs(qij)} x{i} * x{j}\n")
        f.write("] / 2\n")

        # Bounds
        f.write("Bounds\n")
        for i in range(1, n_vars + 1):
            if i in active_vars:
                f.write(f" 0 <= x{i} <= 1\n")
            else:
                f.write(f" x{i} = 0\n")

        # Binaries
        f.write("Binaries\n ")
        for i in range(1, n_vars + 1):
            f.write(f"x{i} ")
            if i % 17 == 0:
                f.write("\n ")
        f.write("\nEnd\n")

    print(
        f"{filename} | "
        f"{len(active_vars)} actives : "
        f"x{active_vars.start}..x{active_vars.stop - 1}"
    )


for i in range(100, 150, 1):
    generate_lp_instance(
        filename=f"pricing_test/pricing_problem_{int(i/10)}_{i%10}.lp",
        seed=100 + i
    )
