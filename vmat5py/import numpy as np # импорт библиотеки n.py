import numpy as np  # импорт библиотеки numpy для работы с числовыми массивами
import matplotlib.pyplot as plt  # импорт matplotlib для построения графиков
import sys  # импорт модуля sys для работы с системными функциями

def lagrange(x_nodes, y_nodes, x):  # определение функции для вычисления многочлена Лагранжа
    px = 0.0  # инициализация переменной для хранения значения полинома
    n = len(x_nodes)  # определение числа узлов интерполяции
    for i in range(n):  # цикл по каждому узлу
        xi, yi = x_nodes[i], y_nodes[i]  # получение координат текущего узла
        term = yi  # инициализация множителя для текущего члена полинома
        for j in range(n):  # вложенный цикл по всем узлам для вычисления базисного полинома
            if j == i:  # пропуск текущего узла в произведении
                continue  # переход к следующей итерации цикла
            xj = x_nodes[j]  # получение координаты другого узла
            term *= (x - xj) / (xi - xj)  # умножение на дробь базисного полинома
        px += term  # накопление вклада текущего члена в итоговое значение
    return px  # возврат значения полинома Лагранжа


def divided_differences(x_nodes, y_nodes):  # вычисление коэффициентов многочлена Ньютона через разделенные разности
    n = len(x_nodes)  # число узлов
    coef = np.array(y_nodes, dtype=float)  # копирование значений y в массив коэффициентов
    for j in range(1, n):  # цикл по порядку разделенных разностей
        for i in range(n - 1, j - 1, -1):  # обратный цикл для вычисления новых разностей
            coef[i] = (coef[i] - coef[i - 1]) / (x_nodes[i] - x_nodes[i - j])  # формула разделенной разности
    return coef  # возврат массива коэффициентов


def newton_divided(x_nodes, coef, x):  # оценка многочлена Ньютона с разделенными разностями
    n = len(coef)  # число коэффициентов
    px = coef[-1]  # начальное значение (последний коэффициент)
    for k in range(n - 2, -1, -1):  # обратный цикл по коэффициентам
        px = px * (x - x_nodes[k]) + coef[k]  # рекуррентная формула Ньютона
    return px  # возврат вычисленного значения


def finite_difference_table(y_nodes):  # построение таблицы конечных разностей (прямые)
    n = len(y_nodes)  # число исходных значений
    table = [np.array(y_nodes, dtype=float)]  # уровень нулевой разности (исходные значения)
    for level in range(1, n):  # цикл по уровням разностей
        prev = table[-1]  # предыдущий уровень разностей
        diff = prev[1:] - prev[:-1]  # вычисление прямых разностей
        table.append(diff)  # добавление нового уровня в таблицу
    return table  # возврат таблицы разностей


def newton_forward(x_nodes, table, x):  # вычисление по формуле прямых конечных разностей (первая форма)
    h = x_nodes[1] - x_nodes[0]  # шаг сетки
    t = (x - x_nodes[0]) / h  # нормированная величина t
    result = table[0][0]  # начальное значение (f(x0))
    factorial = 1  # факториал для знаменателя
    t_prod = 1  # произведение (t)(t-1)...
    for i in range(1, len(table)):  # цикл по порядку разностей
        t_prod *= (t - (i - 1))  # обновление произведения t
        factorial *= i  # обновление факториала
        result += (t_prod / factorial) * table[i][0]  # добавление члена формулы
    return result  # возврат результата


def newton_backward(x_nodes, table, x):  # вычисление по формуле обратных конечных разностей (вторая форма)
    n = len(x_nodes)  # число узлов
    h = x_nodes[1] - x_nodes[0]  # шаг сетки
    t = (x - x_nodes[-1]) / h  # нормированная величина t для последнего узла
    result = table[0][-1]  # начальное значение (f(xn))
    factorial = 1  # факториал для знаменателя
    t_prod = 1  # произведение (t)(t+1)...
    for i in range(1, len(table)):  # цикл по порядку разностей
        t_prod *= (t + (i - 1))  # обновление произведения t
        factorial *= i  # обновление факториала
        result += (t_prod / factorial) * table[i][-1]  # добавление члена формулы
    return result  # возврат результата


def read_table_from_keyboard():  # ввод данных с клавиатуры
    n = int(input("Enter number of points: "))  # количество точек
    x_nodes = []  # список для хранения x
    y_nodes = []  # список для хранения y
    for i in range(n):  # цикл по точкам
        x_val = float(input(f"x[{i}]= "))  # ввод x[i]
        y_val = float(input(f"y[{i}]= "))  # ввод y[i]
        x_nodes.append(x_val)  # добавление в список x
        y_nodes.append(y_val)  # добавление в список y
    return np.array(x_nodes), np.array(y_nodes)  # возврат массивов узлов


def read_table_from_file(filename):  # чтение данных из файла
    data = np.loadtxt(filename)  # загрузка данных из текстового файла
    return data[:,0], data[:,1]  # возврат столбцов x и y


def select_function():  # выбор заранее определенной функции
    funcs = {1: (np.sin, 'sin(x)'), 2: (np.exp, 'exp(x)'), 3: (lambda x: x**2, 'x^2')}  # словарь функций
    print("Select function:")  # вывод приглашения
    for k, v in funcs.items():  # вывод списка функций
        print(f"{k}: {v[1]}")  # печать номера и названия функции
    choice = int(input("Choice: "))  # выбор функции пользователем
    f, name = funcs.get(choice, funcs[1])  # получение выбранной функции, по умолчанию sin(x)
    a = float(input("Interval start a= "))  # ввод начала интервала
    b = float(input("Interval end b= "))  # ввод конца интервала
    m = int(input("Number of points (>=2): "))  # ввод числа точек
    x_nodes = np.linspace(a, b, m)  # равномерная сетка на интервале
    y_nodes = f(x_nodes)  # вычисление значений функции
    return x_nodes, y_nodes, name  # возврат узлов и названия функции


def plot_results(x_nodes, y_nodes, poly_vals, method_name, func_name=None):  # функция построения графиков
    plt.figure()  # создание новой фигуры
    xs = np.linspace(min(x_nodes), max(x_nodes), 300)  # плотная сетка для графика
    if func_name:  # если задано имя исходной функции
        plt.plot(xs, {'sin(x)': np.sin, 'exp(x)': np.exp, 'x^2': lambda x: x**2}[func_name](xs), label=f"Original {func_name}")  # рисование графика исходной функции
    plt.plot(xs, [poly_vals(x) for x in xs], label=f"Interpolation ({method_name})")  # рисование интерполяционного полинома
    plt.scatter(x_nodes, y_nodes, color='red', label='Nodes')  # отображение узлов интерполяции
    plt.legend()  # отображение легенды
    plt.title(f"{method_name} interpolation")  # заголовок графика
    plt.xlabel('x')  # подпись оси x
    plt.ylabel('y')  # подпись оси y
    plt.grid(True)  # включение сетки
    plt.show()  # отображение графика


def main():  # главная функция программы
    print("Data input methods:\n1 - Keyboard\n2 - File\n3 - Predefined function")  # вывод меню методов ввода
    mode = int(input("Select input method (1/2/3): "))  # выбор режима ввода
    if mode == 1:  # если ввод с клавиатуры
        x_nodes, y_nodes = read_table_from_keyboard()  # чтение таблицы с клавиатуры
        func_name = None  # имя функции не задано
    elif mode == 2:  # если ввод из файла
        fname = input("Enter filename: ")  # ввод имени файла
        x_nodes, y_nodes = read_table_from_file(fname)  # чтение данных из файла
        func_name = None  # имя функции не задано
    else:  # если задана предопределенная функция
        x_nodes, y_nodes, func_name = select_function()  # выбор и генерация данных по функции

    idx = np.argsort(x_nodes)  # получение индексов сортировки узлов
    x_nodes, y_nodes = x_nodes[idx], y_nodes[idx]  # сортировка узлов по возрастанию x

    print("\nFinite difference table:")  # вывод заголовка таблицы разностей
    table = finite_difference_table(y_nodes)  # формирование таблицы конечных разностей
    for i, level in enumerate(table):  # вывод каждого уровня разностей
        print(f"Level {i}:", level)  # печать номера уровня и значений

    x_target = float(input("\nEnter target x to approximate: "))  # ввод точки для аппроксимации

    L_val = lagrange(x_nodes, y_nodes, x_target)  # вычисление по Лагранжу
    print(f"Lagrange interpolation at x={x_target}: {L_val}")  # вывод результата

    coef = divided_differences(x_nodes, y_nodes)  # вычисление коэфф. Ньютона
    N_div = newton_divided(x_nodes, coef, x_target)  # вычисление по формуле Ньютона (раздел. разности)
    print(f"Newton (divided) interpolation at x={x_target}: {N_div}")  # вывод результата

    N_fwd = newton_forward(x_nodes, table, x_target)  # вычисление по прямым конечным разностям
    N_bwd = newton_backward(x_nodes, table, x_target)  # вычисление по обратным конечным разностям
    print(f"Newton forward interpolation at x={x_target}: {N_fwd}")  # вывод прямой формы
    print(f"Newton backward interpolation at x={x_target}: {N_bwd}")  # вывод обратной формы

    print("\nComparison of results:")  # вывод заголовка сравнения
    print(f"Lagrange: {L_val}\nNewton divided: {N_div}\nForward: {N_fwd}\nBackward: {N_bwd}")  # печать всех результатов

    plot_results(x_nodes, y_nodes, lambda x: lagrange(x_nodes, y_nodes, x), "Lagrange", func_name)  # построение графика Лагранжа
    plot_results(x_nodes, y_nodes, lambda x: newton_divided(x_nodes, coef, x), "Newton Divided", func_name)  # построение графика Ньютона (разделенные разности)
    
    print("\nTesting completed. Analyze results for accuracy and stability.")  # сообщение об окончании тестирования

if __name__ == '__main__':  # точка входа при запуске скрипта
    main()  # вызов главной функции