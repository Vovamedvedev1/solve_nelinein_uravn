from numpy import linspace, array, abs, sign, max
from matplotlib.pyplot import plot
from sympy import symbols, sympify, diff, lambdify


class Solver:
    def __init__(self, function_str):
        self.x = symbols('x')
        self.f_parse, self.fi_parse = sympify(function_str), sympify(f"{function_str}+x")
        self.df_parse, self.dfi_parse = diff(self.f_parse, self.x), diff(self.fi_parse, self.x)
        self.df2_parse, self.dfi2_parse = diff(self.df_parse, self.x), diff(self.dfi_parse, self.x)
        self.f, self.fi = lambdify(self.x, self.f_parse, 'numpy'), lambdify(self.x, self.fi_parse, 'numpy')
        self.df, self.dfi = lambdify(self.x, self.df_parse, 'numpy'), lambdify(self.x, self.dfi_parse, 'numpy')
        self.df, self.dfi2 = lambdify(self.x, self.df2_parse, 'numpy'), lambdify(self.x, self.dfi2_parse, 'numpy')

    def method_dihotomia(self, a, b, eps, max_iterations):
        x_prev, h, f_a, f_b = a, (b - a) / 2, self.f(a), self.f(b)
        if abs(f_a) < eps:
            return a, 0
        if abs(f_b) < eps:
            return b, 0
        if f_a * f_b > 0:
            raise ValueError(f"f({a}) = {f_a:.6f}, f({b}) = {f_b:.6f}. Функция должна иметь разные знаки на концах интервала.")
        for i in range(max_iterations):
            x_this = x_prev + sign(f_a) * sign(self.f(x_prev)) * h
            h = h / 2
            if abs(self.f(x_this)) < eps:
                return x_this, i + 1
            if abs(x_this - x_prev) < eps:
                return x_this, i + 1
            x_prev = x_this
        raise ArithmeticError(f"Не удалось найти решение за {max_iterations} итераций c точностью {eps} на отрезке [{a};{b}] методом дихотомии")
    
    def method_hord(self, a, b, eps, max_iterations):
        f_a, f_b = self.f(a), self.f(b)
        if abs(f_a) < eps:
            return a, 0
        if abs(f_b) < eps:
            return b, 0
        if f_a * f_b > 0:
            raise ValueError(f"f({a}) = {f_a:.6f}, f({b}) = {f_b:.6f}. Функция должна иметь разные знаки на концах интервала.")
        if f_a > 0:
            x_prev, calc_x_this = b, lambda x_prev_arg: x_prev_arg - (x_prev_arg - a) * self.f(x_prev_arg) / (self.f(x_prev_arg) - f_a)
        else:
            x_prev, calc_x_this = a, lambda x_prev_arg: x_prev_arg - (x_prev_arg - b) * self.f(x_prev_arg) / (self.f(x_prev_arg) - f_b)
        for i in range(max_iterations):
            x_this = calc_x_this(x_prev)
            if abs(x_this - x_prev) < eps:
                return x_this, i + 1
            x_prev = x_this
        raise ArithmeticError(f"Не удалось найти решение за {max_iterations} итераций c точностью {eps} на отрезке [{a};{b}] методом хорд")
    
    def method_simple_iteration(self, x0, a, b, eps, max_iterations):
        xx = linspace(a, b, 1000)
        q, x_prev = max(abs(self.dfi(xx))), x0
        for i in range(max_iterations):
            x_this = self.fi(x_prev)
            if abs(x_this - x_prev) < ((1 - q) / q) * eps:
                return x_this, i + 1
            x_prev = x_this
        raise ArithmeticError(f"Не удалось найти решение за {max_iterations} итераций c точностью {eps} на отрезке [{a};{b}] методом простой итерации")
    
    def neuton_method(self, x0, eps, max_iterations):
        F, result_str = self.f_parse, ""
        for s in range(7):
            print("===============================")
            X = [0, x0, 0]
            count_iterations = 0
            for i in range(max_iterations) :
                X[2] = (X[1] - F.subs(self.x, X[1]) / diff(F, self.x).subs(self.x, X[1])).evalf()
                if i >= 1 and abs((X[2] - X[1]) / (1 - (X[2] - X[1]) / (X[1] - X[0]))) < eps:
                    count_iterations = i + 1
                    break
                X[0], X[1] = X[1], X[2] 
            p = 1 / (1 - (X[2] - X[1])/(X[1] - X[0]))
            result_str += 'Найден корень x[{0}] = {1} с кратностью {2} за {3} итераций\n'.format(s, X[2], p, count_iterations)
            F = F / pow(self.x - X[2], p)
        return result_str

solver = Solver("log(x+16.1)-3*sin(x-0.4)")
#print(solver.method_simple_iteration(-5, -11.63, -5.1, 10**(-3), 10000))
print(solver.neuton_method(-5, 10**(-18), 10000))


        