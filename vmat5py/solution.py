# вариант 7 => 123 =>
# 1 - Многочлен Лагранжа,
# 2 - Многочлен Ньютона с разделенными разностями,
# 3 - Многочлен Ньютона с конечными разностями (1, 2 формулы),

####
# 1. Исходные данные задаются тремя способами:
# a) в виде набора данных (таблицы x,y), пользователь вводит значения с клавиа-
# туры;
# b) в виде сформированных в файле данных (подготовить не менее трех тестовых
# вариантов);
# c) на основе выбранной функции, из тех, которые предлагает программа, напри-
# мер, sin⁡ 𝑥. Пользователь выбирает уравнение, исследуемый интервал и коли-
# чество точек на интервале (не менее двух функций).
# 2. Сформировать и вывести таблицу конечных разностей;
# 3. Вычислить приближенное значение функции для заданного значения аргумен-
# та, введенного с клавиатуры, указанными методами (см. табл. 2). Сравнить по-
# лученные значения;
# 4. Построить графики заданной функции с отмеченными узлами интерполяции и
# интерполяционного многочлена Ньютона/Гаусса (разными цветами);
# 5. Программа должна быть протестирована на различных наборах данных, в том
# числе и некорректных.
# 6. Проанализировать результаты работы программы. 
####

import numpy as np
import matplotlib.pyplot as plt
import sys

def lagrange(x_nodes, y_nodes, x):
    px = 0.0 # полином
    n = len(x_nodes) # число узлов интерполяции
    for i in range(n):
        xi, yi = x_nodes[i], y_nodes[i] # узел интерполяции
        term = yi # начальный множитель
        for j in range(n):
            if j == i:
                continue
            xj = x_nodes[j]
            term *= (x - xj) / (xi - xj) # множитель Лагранжа
        px += term 
    return px

# вычисление коэффицентов для многочлена Ньютона с разделенными разностями
def divided_differences(x_nodes, y_nodes):
    n = len(x_nodes)
    coef = np.array(y_nodes, dtype=float)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (x_nodes[i] - x_nodes[i - j]) # разделенная разность
            print(f"{coef[i]} ({j} {i})", end=" ")
        print()
    for i in range(0,len(coef)):
        print(i, "=", coef[i])

    return coef

# оценка многочлена Ньютона с разделенными разностями
def newton_divided(x_nodes, coef, x):
    n = len(coef)
    px = coef[-1] # начальное значение <=> последний коэффициент
    for k in range(n - 2, -1, -1):
        px = px * (x - x_nodes[k]) + coef[k] # рекуррентная формула Ньютона
    return px


# построение таблицы конечных разностей (прямые)
def finite_difference_table(y_nodes):
    n = len(y_nodes)
    table = [np.array(y_nodes, dtype=float)] # уровень нулевой разности (исходные значения)
    for level in range(1, n):
        prev = table[-1]
        diff = prev[1:] - prev[:-1] # вычисление прямых разностей
        table.append(diff)
    # print table
    return table


# вычисление по формуле прямых конечных разностей (первая форма)
def newton_forward(x_nodes, table, x, y_nodes=None):
    n = len(x_nodes)
    h = x_nodes[1] - x_nodes[0]
    # Индекс базового узла: ищем i0, такое что x_nodes[i0] <= x < x_nodes[i0+1]
    i0 = np.searchsorted(x_nodes, x) - 1
    i0 = max(0, min(n-2, i0))  # границы [0, n-2]
    # i0 — это индекс опорного узла x_{i_0}, относительно которого строится многочлен Ньютона вперёд;
    # он определяется как наибольший индекс, при котором x_{i_0} \leq x < x_{i_0+1}, 
    # вычисляется через np.searchsorted(x_nodes, x) - 1, и затем ограничивается в диапазоне [0, n-2], 
    # чтобы не выйти за границы массива. Например, если x_nodes = [1, 2, 3, 4] и x = 2.6, то i0 = 1, 
    # так как 2 ≤ 2.6 < 3. Это значение нужно для расчёта параметра t = (x - x_nodes[i0]) / h 
    # и выбора нужных разностей из таблицы: table[k][i0] означает конечную разность порядка k, 
    # начинающуюся с узла i0 (например, при k=2, table[2][1] — это Δ^2 y_1).
    # Пересчитываем параметр t относительно x_i0
    t = (x - x_nodes[i0]) / h
    # относительное смещение точки интерполирования x от выбранного базового узла x_{i_0}, измеренное в шагах сетки h. 
    # x — точка, в которой нужно найти значение интерполированной функции,
	# x_{i_0} — значение базового узла,
	# h — равномерный шаг между узлами (предполагается постоянным: h = x_1 - x_0).

    # Начальное значение: функция в опорном узле
    result = y_nodes[i0]
    factorial = 1
    t_prod = 1

    # print("i0", i0)

    # Число доступных уровней конечных разностей от i0
    max_k = n - i0
    for k in range(1, max_k):
        t_prod *= (t - (k - 1))
        factorial *= k
        # берем k-ю разность, начиная с базовexого столбца i0
        delta = table[k][i0]
        # print("Iteration: ", k, "t_prod:", t_prod, "factorial:", factorial, "delta:", delta)
        result += (t_prod / factorial) * delta

    return result
    
# Для 1,5 будет должно быть 5 итераций, а не 6

# вычисление по формуле обратных конечных разностей (вторая форма)
def newton_backward(x_nodes, table, x):
    n = len(x_nodes)
    h = x_nodes[1] - x_nodes[0]
    t = (x - x_nodes[-1]) / h
    result = table[0][-1] # начальное значение (f(x0))
    factorial = 1
    t_prod = 1 # произведение (t)(t+1)
    for i in range(1, len(table)):
        t_prod *= (t + (i - 1))
        factorial *= i
        result += (t_prod / factorial) * table[i][-1]
    return result


def read_table_from_keyboard():
    n = int(input("Введите количество точек: "))
    x_nodes = []
    y_nodes = []
    for i in range(n):
        x_val = float(input(f"Введите x[{i}]: "))
        y_val = float(input(f"Введите y[{i}]: "))
        x_nodes.append(x_val)
        y_nodes.append(y_val)
    return np.array(x_nodes), np.array(y_nodes)


def read_table_from_file(filename):
    data = np.loadtxt(filename)
    return data[:,0], data[:,1]


def select_function():
    funcs = {1: (np.sin, 'sin(x)'), 2: (np.exp, 'exp(x)'), 3: (lambda x: x**2, 'x^2')}
    print("Выберите функцию:")
    for k, v in funcs.items():
        print(f"{k}: {v[1]}")
    choice = int(input("Выбор: "))
    f, name = funcs.get(choice, funcs[1])
    a = float(input("Начало интервала a = "))
    b = float(input("Конец интервала b = "))
    m = int(input("Количество точек (>=2): "))
    x_nodes = np.linspace(a, b, m)
    y_nodes = f(x_nodes)
    return x_nodes, y_nodes, name


def plot_results(x_nodes, y_nodes, poly_vals, method_name, func_name=None, x_target=None):
    plt.figure()
    xs = np.linspace(min(x_nodes), max(x_nodes), 300)
    if func_name:
        plt.plot(xs, 
                 {'sin(x)': np.sin, 'exp(x)': np.exp, 'x^2': lambda x: x**2}[func_name](xs),
                 label=f"Оригинал {func_name}")
    plt.plot(xs, [poly_vals(x) for x in xs], label=f"Интерполяция ({method_name})")
    plt.scatter(x_nodes, y_nodes, color='red', label='Узлы')
    plt.legend()
    plt.title(f"Интерполяция методом {method_name}")
    plt.xlabel('x')
    plt.ylabel('y')
    plt.grid(True)
    if x_target is not None:
        plt.scatter(x_target, poly_vals(x_target), color='green', label='Целевая точка')
        plt.axvline(x=x_target, color='gray', linestyle='--')
        plt.axhline(y=poly_vals(x_target), color='gray', linestyle='--')
    plt.show()

def main():
    print("Способы ввода данных:\n1 - С клавиатуры\n2 - Из файла\n3 - Предопределенная функция")
    mode = int(input("Выберите метод ввода (1/2/3): "))
    if mode == 1:
        x_nodes, y_nodes = read_table_from_keyboard()
        func_name = None
    elif mode == 2:
        fname = input("Введите имя файла: ")
        x_nodes, y_nodes = read_table_from_file(fname)
        func_name = None
    else:
        x_nodes, y_nodes, func_name = select_function()

    # Сортировка узлов
    idx = np.argsort(x_nodes)
    x_nodes, y_nodes = x_nodes[idx], y_nodes[idx]

    # Построение таблицы конечных разностей
    print("\nТаблица конечных разностей:")
    table = finite_difference_table(y_nodes)
    for i, level in enumerate(table):
        print(f"#{i}:", level)

    x_target = float(input("\nВведите значение x для аппроксимации: "))

    # 1) Интерполяция Лагранжа
    L_val = lagrange(x_nodes, y_nodes, x_target)
    print(f"Интерполяция Лагранжа при x={x_target}: {L_val}")

    # 2) Интерполяция Ньютона (разделённые разности)
    coef = divided_differences(x_nodes, y_nodes)
    N_div = newton_divided(x_nodes, coef, x_target)
    print(f"Ньютон (разделённые разности), x={x_target}: {N_div}")

    # 3) Интерполяция Ньютона (конечные разности)
    

    N_bwd = newton_backward(x_nodes, table, x_target)
    N_fwd = newton_forward(x_nodes, table, x_target, y_nodes)

    x_avg_index = int(len(x_nodes) / 2)
    x_avg = x_nodes[x_avg_index]
    left = x_target < x_avg

    if (left):
        print(f"Ньютон (forward), x={x_target}: {N_fwd}")
    else:
        print(f"Ньютон (backward), x={x_target}: {N_bwd}")  
    
    # Построение графиков с корректной передачей y_nodes
    plot_results(x_nodes, y_nodes,
                 lambda x: lagrange(x_nodes, y_nodes, x),
                 "Лагранж", func_name, x_target)
    plot_results(x_nodes, y_nodes,
                 lambda x: newton_divided(x_nodes, coef, x),
                 "Ньютон (распред.)", func_name, x_target)
    
    plot_results(x_nodes, y_nodes,
                lambda x: newton_forward(x_nodes, table, x, y_nodes),
                "Ньютон (forward)", func_name, x_target)

    plot_results(x_nodes, y_nodes,
                lambda x: newton_backward(x_nodes, table, x),
                "Ньютон (backward)", func_name, x_target)

    print("\nТестирование завершено. Проанализируйте результаты на точность и устойчивость.")
     # Оценка погрешностей (если известна функция)
    if func_name is not None:
        # Вычисляем истинное значение функции в x_target
        true_val = {
            'sin(x)': np.sin,
            'exp(x)': np.exp,
            'x^2': lambda x: x**2
        }[func_name](x_target)

        # Составляем словарь ошибок (Абсолютная погрешность)
        errors = {
            'Лагранж': abs(L_val - true_val),
            'Ньютон (разделённые разности)': abs(N_div - true_val),
            'Ньютон (прямой)': abs(N_fwd - true_val),
            'Ньютон (обратный)': abs(N_bwd - true_val)
        }

        # Находим метод с минимальной ошибкой.
        # Если несколько ошибок одинаковы, min() вернёт первый ключ по порядку вставки:
        #    'Лагранж', затем 'Ньютон (разделённые разности)', 'Ньютон (прямой)', 'Ньютон (обратный)'.
        best_method = min(errors, key=errors.get)

        print(f"\nЛучший метод: {best_method}")
        print("Пояснение: этот метод даёт наименьшую погрешность интерполяции в заданной точке.")
    else:
        # Когда func_name == None (нет аналитической функции),
        # рекомендуем Newton (divided differences) по критерию численной устойчивости
        best_method = 'Ньютон (разделённые разности)'
        print(f"\nРекомендуемый метод: {best_method}")
        print("Пояснение: многочлен Ньютона с разделёнными разностями проще обновлять при добавлении новых узлов и численно устойчивее.")

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"Произошла ошибка: {e}")
        sys.exit(1)