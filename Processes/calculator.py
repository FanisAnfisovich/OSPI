from Processes.tools import*
from Processes.Koefficient_1 import*
import numpy as np
import math
class UPSD:

    def __init__(self, enter):
        self.enter = enter
        print(enter)

        # Изменения для Артура 16_09

    def get_D(self, x):
        d_D_0 = [0.045, 0.048, 0.052, 0.058, 0.073, 0.088, 0.101, 0.115, 0.130, 0.144, 0.173, 0.183, 0.202,
                 0.204, 0.229, 0.231, 0.260, 0.262, 0.289, 0.306, 0.333, 0.346, 0.367, 0.404, 0.407, 0.433,
                 0.458, 0.462, 0.511, 0.524, 0.543, 0.577, 0.596, 0.611, 0.716, 0.722, 0.733, 0.754, 0.776,
                 0.795, 0.815, 0.866, 0.895, 0.917, 1.010, 1.023, 1.035, 1.048, 1.086, 1.128, 1.155, 1.193, 1.222,
                 1.275, 1.302, 1.333, 1.432, 1.443, 1.467, 1.553, 1.591, 1.629, 1.732, 1.790, 1.833, 2.021,
                 2.045, 2.071, 2.095, 2.173, 2.309, 2.387, 2.444, 2.588, 2.598, 2.716, 2.864, 2.887, 2.933, 3.106,
                 3.175, 3.182, 3.259, 3.464, 3.579, 3.623, 3.666, 4.091, 4.141, 4.345, 4.406, 4.659, 4.773, 4.980,
                 5.176, 5.207, 5.431, 5.454, 5.727, 6.212, 6.518, 7.603, 7.247, 8.282, 8.690, 9.317, 9.776, 10.353,
                 10.950, 11.388, 11.948, 12.423, 13.133, 14.493, 15.207, 16.565, 17.362, 18.634, 20.152, 20.706, 21.863,
                 22.774, 23.896, 24.845, 26.069]
        for i in d_D_0:
            if i >= x:
                x = i
                break
        return x


    # функция ввода значений толщины смазочного слоя
    def get_h_p1i(self, h_min, h_max):
        numbers = []
        # Цикл продолжается, пока в списке меньше 3 чисел
        while len(numbers) < 4:
            x = float(input(f"Введите значение толщины смазочных слоя {len(numbers) + 1}: "))
            # Проверяем условие 0 < x < 8
            if h_min <= x <= h_max:
                numbers.append(x)
            else:
                print(f"Значение {x} не удовлетворяет условию {h_min} < x < {h_max}, попробуйте еще раз")

            # Сообщаем, сколько еще чисел нужно ввести
            if len(numbers) < 3:
                print(f"Нужно ввести еще {4 - len(numbers)} значений")

        return numbers

    # функция вычисления  режимных параметров рабюочей и нерабочей сторон подшипника
    def get_x_1i(self, x_12, h_p1i, beta, mu_1, omega, theta_p, R_avg, c_1, p_1, delta):
        х_1i = [0, 0, 0, 0]
        for i in range(len(h_p1i)):
            х_1i[i] = (beta * mu_1 * omega * theta_p * R_avg ** 2) / (c_1 * p_1 * h_p1i[i] ** 2)
        x_2i = [0, 0, 0, 0]
        if x_12 == 1:
            return х_1i
        else:
            for y in range(len(h_p1i)):
                x_2i[y] = х_1i[y] * (h_p1i[y] ** 2 / (delta - h_p1i[y]) ** 2)
            return x_2i

    # выбор значения коэффицентов P_1i и P_2i из таблицы 3.2
    def get_P(self, phi, X):
        P = []
        table = {
            0.50: [0.007626, 0.032189, 0.037546, 0.042903, 0.042964, 0.043024],
            0.55: [0.080224, 0.091247, 0.087945, 0.087643, 0.080177, 0.075711],
            0.60: [0.154804, 0.143693, 0.132940, 0.122186, 0.113782, 0.105378]
        }

        # Проверка наличия значений Phi в таблице
        if phi not in table:
            raise ValueError(f"Значение phi={phi} не найдено в таблице")

        X_values = [0, 0.5, 1.0, 1.5, 2.0, 2.5]

        for y in range(len(X)):
            if X[y] < 0 or X[y] > 2.5:
                raise ValueError(f"Значение X={X[y]} вне диапазона таблицы (0-2.5)")

            # Линейная интерполяция
            i = 0
            while i < len(X_values) - 1 and X[y] > X_values[i + 1]:
                i += 1

            if X[y] == X_values[i]:
                P.append(table[phi][i])
            else:
                # Линейная интерполяция между i и i+1
                p1 = table[phi][i]
                p2 = table[phi][i + 1]
                x1 = X_values[i]
                x2 = X_values[i + 1]
                x_br = p1 + (p2 - p1) * (X[y] - x1) / (x2 - x1)
                P.append(x_br)

        return P

    # вычисление суммарных гидродинамических реакций смазочных слоев
    def P_summ(self, wn, P_12, mu_1, omega, R_avg, theta_p, R_2, R_1, h_p1i, z_p, lamda, delta):
        P_w = [0, 0, 0, 0]  # рабочая сторона
        for i in range(len(P_12)):
            P_w[i] = P_12[i] * (mu_1 * omega * R_avg ** 3 * theta_p ** 2 * (R_2 - R_1)) / (h_p1i[i] ** 2) * (
                        z_p * 2 / lamda)
        P_nw = [0, 0, 0, 0]  # нерабочая сторона
        if wn == 1:
            return P_w
        else:
            for y in range(len(P_12)):
                P_nw[y] = P_12[y] * (mu_1 * omega * R_avg ** 3 * theta_p ** 2 * (R_2 - R_1)) / (
                            delta - h_p1i[y]) ** 2 * (z_p * 2 / lamda)
            return P_nw

    def get_P_i(self, P_summ_w, P_summ_nw):
        P_i = [0, 0, 0, 0]
        for g in range(len(P_summ_w)):
            P_i[g] = (P_summ_w[g] - P_summ_nw[g])

        return P_i

    def get_h_p1(self, F_A, P_i, h_p1i):

        indices = np.argsort(P_i)  # Индексы для сортировки P_i по возрастанию
        y = np.array(P_i)[indices]  # Теперь y: [1643.99, 3251.46, 6646.81, 15703.94]
        x = np.array(h_p1i)[indices]  # Соответствующий x: [5.5e-05, 4.5e-05, 3.5e-05, 2.5e-05]

        # Шаг 2: Линейная интерполяция (теперь y возрастает)
        x_interpolated = np.interp(F_A, y, x)
        return (x_interpolated)

    # выбор значения коэффицентов N_1 и N_2 из таблицы 3.3
    def get_N(self, phi, X):
        table = {
            0.50: [1.046610, 0.726689, 0.610591, 0.494693, 0.443376, 0.392060],
            0.55: [1.074422, 0.750912, 0.634858, 0.518804, 0.466181, 0.413558],
            0.60: [1.099917, 0.779674, 0.662676, 0.545679, 0.491418, 0.437156]
        }

        # Проверка наличия значений Phi в таблице
        if phi not in table:
            raise ValueError(f"Значение phi={phi} не найдено в таблице")

        X_values = [0, 0.5, 1.0, 1.5, 2.0, 2.5]

        if X < 0 or X > 2.5:
            raise ValueError(f"Значение X={X} вне диапазона таблицы (0-2.5)")

        # Линейная интерполяция
        i = 0
        while i < len(X_values) - 1 and X > X_values[i + 1]:
            i += 1

        if X == any(X_values):
            N = table[phi][i]
        else:
            # Линейная интерполяция между i и i+1
            N1 = table[phi][i]
            N2 = table[phi][i + 1]
            x1 = X_values[i]
            x2 = X_values[i + 1]
            x_br = N1 + (N2 - N1) * (X - x1) / (x2 - x1)
            N = x_br
        return N

    def get_h_min(self, phi, X):
        table = {
            0.50: [0.976450, 0.856689, 0.785597, 0.714505, 0.673226, 0.631946],
            0.55: [0.775345, 0.632397, 0.563210, 0.494022, 0.454828, 0.415633],
            0.60: [0.584517, 0.456377, 0.379562, 0.302746, 0.261944, 0.221142]
        }

        # Проверка наличия значений Phi в таблице
        if phi not in table:
            raise ValueError(f"Значение phi={phi} не найдено в таблице")

        X_values = [0, 0.5, 1.0, 1.5, 2.0, 2.5]

        if X < 0 or X > 2.5:
            raise ValueError(f"Значение X={X} вне диапазона таблицы (0-2.5)")

        # Линейная интерполяция
        i = 0
        while i < len(X_values) - 1 and X > X_values[i + 1]:
            i += 1

        if X == any(X_values):
            h = table[phi][i]
        else:
            # Линейная интерполяция между i и i+1
            h1 = table[phi][i]
            h2 = table[phi][i + 1]
            x1 = X_values[i]
            x2 = X_values[i + 1]
            x_br = h1 + (h2 - h1) * (X - x1) / (x2 - x1)
            h = x_br
        return h

    def get_t_max(self, phi, X):
        table = {
            0.50: [0.485980, 0.309196, 0.253658, 0.198119, 0.175416, 0.152713],
            0.55: [0.511331, 0.329558, 0.272931, 0.216304, 0.192453, 0.168602],
            0.60: [0.555370, 0.363433, 0.305312, 0.247192, 0.221798, 0.196405]
        }

        X_values = [0, 0.5, 1.0, 1.5, 2.0, 2.5]

        if X < 0 or X > 2.5:
            raise ValueError(f"Значение X={X} вне диапазона таблицы (0-2.5)")

        # Линейная интерполяция
        i = 0
        while i < len(X_values) - 1 and X > X_values[i + 1]:
            i += 1

        if X == any(X_values):
            t = table[phi][i]
        else:
            # Линейная интерполяция между i и i+1
            t1 = table[phi][i]
            t2 = table[phi][i + 1]
            x1 = X_values[i]
            x2 = X_values[i + 1]
            x_br = t1 + (t2 - t1) * (X - x1) / (x2 - x1)
            t = x_br
        return t

    def  calc_x(self):  # Функция расчета
        R2 = self.enter.get('R2') # Наружный радиус подушки
        R1 = self.enter.get('R1') # Внутренний радиус подушки
        theta_ppi = self.enter.get('theta_ppi') # Угол охвата подушки
        phi_p = self.enter.get('phi_p') # Степень нереверсивности подушки
        z_p = self.enter.get('z_p') # Число подушек на одной стороне
        delta = self.enter.get('delta') # Суммарный осевой зазор в подшипнике
        R_g = self.enter.get('R_g') # Наружный радиус упорного гребня
        L_g = self.enter.get('L_g') # Толщина упорного гребная
        R_k1 = self.enter.get('R_k1') # Внутренний радиус корпуса подшипника над упорным гребнем
        R_v1 = self.enter.get('R_v1') # радиус шейки вала под подпятником на рабочей стороне
        R_v2 = self.enter.get('R_v2') # Радиус шейки вала под подпятником на нерабочей стороне
        R_k2 = self.enter.get('R_k2') # Внутренний радиус подпятника над шейкой вала
        L_v1 = self.enter.get('L_v1') # Осевая длина свободного участка над шейкой вала на рабочей стороне
        L_v2 = self.enter.get('L_v2') # Осевая длина свободного участка над шейкой вала на нерабочей стороне
        delta_1min = self.enter.get('delta_1min') # Минимальный Зазор в первом уплотнительном кольце
        delta_1max = self.enter.get('delta_1max') # Максимальный Зазор в первом уплотнительном кольце
        delta_2min = self.enter.get('delta_2min') # Минимальный Зазор во втором уплотнительном кольце
        delta_2max = self.enter.get('delta_2max') # Максимальный Зазор во втором уплотнительном кольце
        B_1 = self.enter.get('B_1') # Ширина первого уплотнительного кольца
        B_2 = self.enter.get('B_2') # Ширина второго уплотнительного кольца
        R_y1 = self.enter.get('R_y1') # Радиус шейки вала под первым уплотнительным кольцом
        R_y2 = self.enter.get('R_y2') # Радиус шейки вала под вторым уплотнительным кольцом
        n = self.enter.get('n') # Частота вращения ротора
        print(type(n))
        delta_p = self.enter.get('delta_p') # Перепад давления смазки на входе и выходе из подшипника
        t_0 = self.enter.get('t_0') # Температура смазки на входе в подшипник
        mark = self.enter.get('mark') # Марка применяемой смазки
        F_A = self.enter.get('F_A') # Нагрузка на подшипник





        mu_1 = 0.019
        mu_k = 0.008
        c_1 = 1807
        p_1 = 860
        h_p1i_count = 4  # кол-во заданных значений смазочного слоя
        h_p0 = 1
        delta_tk = 30











        p_avg = 865
        mu_avg = 0.0262
        K_e = 1
        alpha = 0.62
        mu_max = 0.005





        # 1 постоянные величины
        theta_p = theta_ppi * math.pi / 180
        omega = (n * math.pi) / 30
        R_avg = 0.5 * (R1 + R2)
        h_p0 = 0.5 * delta
        lamda = (2 * R_avg * theta_p) / (R2 - R1)
        theta_mp = (2 * math.pi - z_p * theta_p) / z_p

        # допустимый перепад температур
        delta_t = 20

        # температура смазки на входе в смазочные слои
        t_1 = t_0 + delta_t

        # верхняя граница диапазона изменения температуры в смазочном слое
        t_k = t_1 + delta_tk

        # значение температурного коэффициента
        beta = (1 / (t_k - t_1)) * (mu_1 / mu_k)

        #  минимально допустимое (по параметру х1) для рабочей стороны подшипника значение толщины смазочного слоя под линиями опирания подшипников
        h_p1d = sqrt((beta * mu_1 * omega * R_avg ** 2 * theta_p) / (2.5 * c_1 * p_1))

        # задаются несколько значений толщины смазочного слоя
        h_p1i = self.get_h_p1i(h_p1d, h_p0)
        # режимные параметры х1i и неравновесных сторон подшипника

        х_1i = self.get_x_1i(1, h_p1i, beta, mu_1, omega, theta_p, R_avg, c_1, p_1, delta)
        х_2i = self.get_x_1i(2, h_p1i, beta, mu_1, omega, theta_p, R_avg, c_1, p_1, delta)

        # значение коэфф несущей способности единичных подушек с рабочей и нерабочей сторон подшипника
        P_1i = self.get_P(phi_p, х_1i)  # рабочая сторона
        P_2i = self.get_P(phi_p, х_2i)  # не рабочая сторона

        # вычисление суммарных гидродинамических реакций смазочных слоев
        P_summ_w = self.P_summ(1, P_1i, mu_1, omega, R_avg, theta_p, R2, R1, h_p1i, z_p, lamda, delta)
        P_summ_nw = self.P_summ(2, P_1i, mu_1, omega, R_avg, theta_p, R2, R1, h_p1i, z_p, lamda, delta)
        P_i = self.get_P_i(P_summ_w, P_summ_nw)

        # print(P_i, "\n") ВЫВОДИТ +- НОРМ

        # фактическое значение толщины смазочного слоя
        h_p1 = self.get_h_p1(F_A, P_i, h_p1i)

        # фактические значения режимных параметров
        X_1 = (beta * mu_1 * omega * theta_p * R_avg ** 2) / (c_1 * p_1 * h_p1 ** 2)
        X_2 = X_1 * (h_p1 ** 2 / (delta - h_p1) ** 2)

        # коэфф потерь мощности на трение в смазочных слоях единичных подушек
        N_1 = self.get_N(phi_p, X_1)
        N_2 = self.get_N(phi_p, X_2)

        # потери мощности на трение в смазочных слоях всех подушек на рабочей и не рабочей сторнах
        N_gd = mu_1 * omega ** 2 * R_avg ** 3 * theta_p * (R2 - R1) * z_p * (N_1 / h_p1 + N_2 / (delta - h_p1))
        mu_1 = 0.0201
        # число рейнольдса для свободного участка
        Re_g = 2 * p_1 * omega * R_g * (R_k1 - R_g) / mu_1

        # +- НОРМ но изза графика чуть другие значениЯ

        # коэфф трения
        f_g = 1.8 * 10 ** (-2) / Re_g ** 0.24

        # потери мощности на трение между наружней поверхностью упорного гребня икорпусом подшипника
        N_g = 2830 * omega ** 3 * f_g * R_g ** 4 * L_g

        # Вычисляется средняя температура смазки в зоне свободных участков между валом и подшипниками:
        t_avg = 0.5 * (t_0 + t_1)

        # Вычисляется числа Рейнольдса для свободных участков между валом и подшипниками:
        Re_v1 = 2 * p_avg * omega * R_v1 * (R_k2 - R_v1) / mu_avg
        Re_v2 = 2 * p_avg * omega * R_v2 * (R_k2 - R_v2) / mu_avg

        # Вычисляются коэффициенты трения:
        f_v1 = 1.8 * 10 ** (-2) / Re_v1 ** 0.24
        f_v2 = 1.8 * 10 ** (-2) / Re_v2 ** 0.24

        # Вычисляется потерь мощности на трение для свободных участков между валом и подшипниками:
        N_v = 2830 * omega ** 3 * (f_v1 * R_v1 ** 4 * L_v1 + f_v2 * R_v2 ** 4 * L_v2)

        # Вычисляется суммарные потери мощности на трение свободных участков вращающегося вала о смазку («дисковые» потери):
        N_d = N_g + N_v
        mu_1 = 0.019
        # Вычисляется число Рейнольдса для межподушечных каналов:
        Re_mp = (p_1 * omega * R_avg ** 2 * theta_mp) / mu_1

        #  Вычисляется потери мощности на трение в межподушечных каналах на обеих сторонах подшипника:
        N_mp = (1.328 * z_p * omega ** 3 * p_1 * R_avg ** 4 * (R2 - R1) * theta_mp) / sqrt(Re_mp)

        #  Вычисляется потери мощности на трение в зазорах уплотнительных колец:
        # при сливе смазки через два уплотнительных кольца
        N_y = 2 * math.pi * omega ** 2 * mu_1 * ((R_y1 ** 3 * B_1 / delta_1min) + (R_y2 ** 3 * B_2 / delta_2min))

        #  при сливе смазки через одно уплотнительное кольцо
        # N_y = 2 * math.pi * omega ** 2 * mu_1 * (R_y1 ** 3 * B_1 / delta_1min)

        # Вычисляются суммарные потери мощности на трение в упорном подшипнике:
        N_summ = N_gd + N_d + N_mp + N_y

        # удельный расход смазки
        Q_ = 1 / (c_1 * p_1 * delta_t)

        # Вычисляется необходимый расход смазки через подшипник:
        Q_n = N_summ * Q_

        # Вычисляется минимальный расход смазки через зазоры уплотнительных колец:
        # — при сливе смазки через два уплотнительных кольца:
        Q_y = (math.pi * delta_p / (6 * mu_1)) * ((R_y1 * delta_1min ** 3 / B_1) + (R_y2 * delta_2min ** 3 / B_2)) * K_e

        # — при сливе смазки через одно уплотительное кольцо:
        Q_y = (math.pi * delta_p * R_y1 * delta_1min ** 3 / (6 * mu_1 * B_1)) * K_e

        # Вычисляется расход смазки через дроссельное отверстие жижера:
        Q_0 = Q_n - Q_y

        # Вычисляется площадь проходного сечения S_0 и диаметр d_0 дроссельного отверстия:
        S_0 = Q_0 / (alpha * sqrt(2 * delta_p / p_1))

        d_0 = sqrt(4 * S_0 / math.pi)
        # коэфф минимальной толщины и максимальной температуры
        h_min = self.get_h_min(phi_p, X_1)
        t_max1 = self.get_t_max(phi_p, X_1)

        # Вычисляется минимальная толщина и максимальная температура смазочного слоя, а также температура смазки на выходе из подшипника:
        h_min = h_p1 * h_min
        t_max2 = t_1 + 6 * (X_1 / beta) * t_max1
        t_2 = t_1
        # среднее значение коэфф динамической вязкости
        mu_d = 0.5 * (mu_1 + mu_max)

        # — вычисляется поправочный  коэффициент
        K_A = 1 - 0.315 * lamda * th(lamda)

        # коэффициент вязкого сопротивления смазочного слоя подшипника
        K = (mu_d * R_avg ** 3 * theta_p ** 3 * (R2 - R1) * z_p * K_A) / h_p1 ** 3

        # коэфф демпфирования
        K_u = 0.5 * K * R_avg ** 2

        # вычисляется коэф жесткости смазочного слоя при изгибе
        h_p11 = 1.1 * h_p1
        h_p12 = 0.9 * h_p1
        # режимные параметры х1i и неравновесных сторон подшипника
        h_p11_mass = [h_p11]
        х_11m = self.get_x_1i(1, h_p11_mass, beta, mu_1, omega, theta_p, R_avg, c_1, p_1, delta)
        x_11 = [х_11m[0]]

        P_11m = self.get_P(phi_p, x_11)
        P_11 = [P_11m[0]]

        P_11m = self.P_summ(1, P_11, mu_1, omega, R_avg, theta_p, R2, R1, h_p11_mass, z_p, lamda, delta)
        P_11 = P_11m[0]

        h_p12_mass = [h_p12]
        х_12m = self.get_x_1i(1, h_p12_mass, beta, mu_1, omega, theta_p, R_avg, c_1, p_1, delta)
        x_12 = [х_12m[0]]
        P_12m = self.get_P(phi_p, x_12)
        P_12 = [P_12m[0]]
        P_12m = self.P_summ(1, P_12, mu_1, omega, R_avg, theta_p, R2, R1, h_p12_mass, z_p, lamda, delta)
        P_12 = P_12m[0]

        # вычисляется значение коэфф жесткости смазочного слоя подшипника при осевых колебаниях
        C = abs((P_12 - P_11) / (h_p12 - h_p11))

        # вычисляется значение коэфф жесткости смазочного слоя подшипника при изгибе вала
        C_u = 0.5 * C * R_avg ** 2

        Q_ymax = (math.pi * delta_p / (6 * mu_1)) * (
                    (R_y1 * delta_1max ** 3 / B_1) + (R_y2 * delta_2max ** 3 / B_2)) * K_e

        Q_max = Q_ymax + Q_0

        print(f"h_p1={h_p1}", "\n",
              f"N={N_summ}", "\n",
              f"Qn={Q_n}", "\n",
              f"Qmax={Q_max}", "\n",
              f"hmin={h_min}", "\n",
              f"tmax={t_max2}", "\n",
              f"t2={t_2}", "\n",
              f"Cu={C_u}", "\n",
              f"Ku={K_u}", "\n",
              f"d_0={d_0}")

        pass

class OSPI1:
    import math
    import pandas as pd

    def ln(x):
        x = math.log(x)
        return x

    def sqrt(x):
        x = math.sqrt(x)
        return x

    def cos(x):
        x = math.cos(x)
        return x

    def sin(x):
        x = math.sin(x)
        return x

    def th(x):
        x = math.tanh(x)
        return x

    def get_h_pi(m_0, E, phi_mass):
        h_pi = list()
        for j in range(len(E)):
            mass = list()
            for i in range(len(phi_mass)):
                mass.append((1 - m_0) * (1 - E[j] * math.cos(phi_mass[i])))
            h_pi.append(mass)
        return (h_pi)

    def get_P_p_(P_mass, phi_mass, KP1, KP2, E):
        P_p_ = list()

        for j in range(len(E)):
            mass = 0
            for i in range(len(phi_mass)):
                mass = mass + P_mass[j][i] * math.cos(phi_mass[i])
            mass = mass * KP1 * KP2
            P_p_.append(mass)
        return (P_p_)

    def get_P_p(mu_1, omega, R, theta_p, B, delta, P_p_):
        P_p = list()

        for j in range(len(P_p_)):
            P_p.append(mu_1 * omega * R ** 3 * theta_p ** 2 * B * P_p_[j] / delta ** 2)

        return (P_p)

    def get_h_pi_(m_0, phi_mass, E_):
        mass = list()

        for j in range(len(phi_mass)):
            mass.append((1 - m_0) * (1 - E_ * math.cos(phi_mass[j])))

        return (mass)

    def get_X_hpi(h_pi_, X_delta):
        mass = list()

        for j in range(len(h_pi_)):
            mass.append(X_delta / h_pi_[j] ** 2)

        return (mass)

    d = 0.065
    B = 0.03
    theta_p = 60
    H = 0.015
    theta_p_ = 0.5
    z_p = 5
    delta = 0.000085
    h_p0 = 0.000065
    B_1 = 0.015
    B_2 = 0.008
    n = 10500
    delta_p = 0.146 * 10 ** 6
    t_0 = 40
    delta_t = 20
    F = 2500
    R = 0.0325

    theta_p = theta_p * math.pi / 180
    theta_mp = (2 * math.pi / z_p) - theta_p
    m_0 = 1 - h_p0 / delta
    omega = math.pi * n / 30
    lamda = d * theta_p / B
    lamda_0 = B / d
    KP1 = 2 - 0.5 * lamda
    KP2 = 0.65 + 0.7 * lamda_0

    t_1 = t_0 + delta_t
    t_12 = t_1
    t_k = t_1 + 30

    mu_1 = 0.0187
    mu_k = 0.0068

    beta = (1 / (t_k - t_1)) * ln(mu_1 / mu_k)

    c_1 = 1821
    p_1 = 874

    X_delta = beta * mu_1 * omega * R ** 2 * theta_p / (c_1 * p_1 * delta ** 2)

    phi_mass = list()

    for i in range(1, 6):
        phi_mass.append((2 * math.pi / 5) * (i - 1))

    E_max = 1 / cos(phi_mass[0]) * (1 - 0.05 / (1 - m_0))
    E_pr = 1 / cos(phi_mass[0]) * (1 - 1 / (1 - m_0) * sqrt((X_delta / 10)))
    E_d = min(E_max, E_pr)

    alpha_F = 0.9
    P_1_ = alpha_F * F * delta ** 2 / (cos(phi_mass[0]) * mu_1 * omega * R ** 3 * theta_p ** 2 * B * KP1 * KP2)

    h_p1_z = 0.314

    m_1 = 1 - h_p1_z

    E = (m_1 - m_0) / (cos(phi_mass[0]) * (1 - m_0))
    E = round(E, 1)
    E_i = list()
    E_i.append(E - 0.1)
    E_i.append(E)
    E_i.append(E + 0.1)

    h_pi = get_h_pi(m_0, E_i, phi_mass)

    P_mass = [[0.5266, 0.1312, 0, 0, 0.1312], [0.8705, 0.1452, 0, 0, 0.1452], [1.2596, 0.1588, 0, 0, 0.1588]]

    P_p_ = get_P_p_(P_mass, phi_mass, KP1, KP2, E_i)
    P_p = get_P_p(mu_1, omega, R, theta_p, B, delta, P_p_)

    E_z = 0.59  # ИЗ ГРАФИКА 3.14

    h_pi_z = get_h_pi_(m_0, phi_mass, E_z)
    X_hpi_z = get_X_hpi(h_pi_z, X_delta)

    N_i_ = [0.6439, 0.8811, 0.9635, 0.9635, 0.8811]
    N_gd_ = 0
    i = 0
    for i in range(len(N_i_)):
        N_gd_ = N_gd_ + N_i_[i] / h_pi_z[i]

    N_gd = mu_1 * omega ** 2 * R ** 3 * theta_p * B * N_gd_ / delta

    Re_mp = omega * R * H * p_1 / mu_1
    N_mp = 0.03 * mu_1 * omega ** 2 * R ** 3 * theta_mp * B * z_p * Re_mp ** 0.75 / H

    delta_1 = 0.005 * R
    delta_delta = 0.05 * 10 ** -3
    delta_0 = 0.05 * 10 ** -3 * round(delta_1 / delta_delta)
    delta_0 = round(delta_0, 10)
    delta_11 = round(delta_0 - delta_delta, 7)
    delta_12 = delta_0
    delta_13 = round((delta_12 + delta_delta), 7)
    delta_1i = [delta_11, delta_12, delta_13]

    N_y_i = list()
    i = 0
    for i in range(3):
        N_y_i.append(2 * math.pi * R ** 3 * omega ** 2 * mu_1 * ((B_1 + B_2) / delta_1i[i]))

    N_summ_i = list()
    i = 0
    for i in range(3):
        N_summ_i.append(N_gd + N_mp + N_y_i[i])

    Q_i = list()
    for i in range(3):
        Q_i.append(math.pi * R * delta_p * delta_1i[i] ** 3 * (1 / B_1 + 1 / B_2) * (1 + 1.5 * E_z ** 2) / (6 * mu_1))

    delta_t_1i = list()
    for i in range(3):
        delta_t_1i.append(N_summ_i[i] / (c_1 * p_1 * Q_i[i]))

    delta_z = 0.13 * 10 ** -3
    Q_z = 0.8509 * 10 ** -4
    N_y_z = 861
    N_summ_z = 2842

    X_hp1_z = 0.6761
    t_max1_ = 1.2873  # ИЗ ТАБЛИЦЫ 3.19

    t_max = t_1 + X_hp1_z * t_max1_ / beta
    m_i_z = 1 - h_p1_z

    h_min_ = 0.2687  # ИЗ ТАБЛИЦЫ 3.16

    h_min = h_min_ * delta

    E_1 = E_z - 0.02
    E_2 = E_z + 0.02

    h_p1i_ = get_h_pi_(m_0, phi_mass, E_1)
    P_1i_ = [0.7563, 0.1411, 0, 0, 0.1411]

    h_p2i_ = get_h_pi_(m_0, phi_mass, E_2)
    P_2i_ = [0.9083, 0.1466, 0, 0, 0.1466]

    KS_i = list()
    for i in range(z_p):
        KS_i.append(abs((P_2i_[i] - P_1i_[i]) / (h_p2i_[i] - h_p1i_[i])))

    KS = 0.5 * (KS_i[0] + KS_i[1] + KS_i[2] + KS_i[3] + KS_i[4])

    i = 0
    KSX = 0
    for i in range(z_p):
        KSX = KSX + KS_i[i] * cos(math.pi / 2 - phi_mass[i]) ** 2

    i = 0
    KSY = 0
    for i in range(z_p):
        KSY = KSY + KS_i[i] * cos(0 - phi_mass[i]) ** 2

    C = KS * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3
    C_x = KSX * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3
    C_y = KSY * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3

    E_z = E_2
    t_max_i_ = [1.2873, 1.7282, 1.9166, 1.9166, 1.7282]  # ИЗ ТАБЛИЦЫ 3.19

    t_max_i = list()
    i = 0
    for i in range(len(t_max_i_)):
        t_max_i.append(t_1 + X_hpi_z[i] * t_max_i_[i] / beta)

    mu_max_i = [0.00788, 0.01354, 0.01656, 0.01656, 0.01354]  # ПО ПРИЛОЖЕНИЮ 1

    mu_avg_i = list()
    i = 0
    for i in range(len(mu_max_i)):
        mu_avg_i.append(0.5 * (mu_1 + mu_max_i[i]))

    KD_i = list()
    i = 0
    for i in range(len(mu_avg_i)):
        KD_i.append(mu_avg_i[i] / (h_pi_z[i]) ** 3)

    KD = 0.5 * (KD_i[0] + KD_i[1] + KD_i[2] + KD_i[3] + KD_i[4])

    i = 0
    KDX = 0
    for i in range(z_p):
        KDX = KDX + KD_i[i] * cos(math.pi / 2 - phi_mass[i]) ** 2

    i = 0
    KDY = 0
    for i in range(z_p):
        KDY = KDY + KD_i[i] * cos(0 - phi_mass[i]) ** 2

    K = KD * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3

    K_x = KDX * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3
    K_y = KDY * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3

class OSPI2:
    def ln(x):
        x = math.log(x)
        return x

    def sqrt(x):
        x = math.sqrt(x)
        return x

    def cos(x):
        x = math.cos(x)
        return x

    def sin(x):
        x = math.sin(x)
        return x

    def th(x):
        x = math.tanh(x)
        return x

    def get_phi_p_i():
        phi_p_i = list()
        mass = list()
        for i in range(3):
            mass = list()
            for j in range(5):
                mass.append(math.pi * ((j + 1) * 2 - 1) / 5)
            phi_p_i.append(mass)
        return phi_p_i

    def get_E_max(phi_p_i, m_0):
        E_max = list()
        for i in range(len(phi_p_i)):
            E_max.append(1 / math.cos(phi_p_i[i][0]) * (1 - 0.05 / (1 - m_0)))
        return E_max

    def get_E_pr(phi_p_i, m_0, X_delta):
        E_pr = list()
        for i in range(len(phi_p_i)):
            E_pr.append(1 / math.cos(phi_p_i[i][0]) * (1 - 1 / (1 - m_0) * sqrt(X_delta[i] / 10)))
        return E_pr

    def get_h_pi_(m_0, E, phi_mass):
        h_pi = list()
        for j in range(3):
            mass = list()
            for i in range(5):
                mass.append((1 - m_0) * (1 - E * math.cos(phi_mass[j][i])))
            h_pi.append(mass)
        return (h_pi)

    def get_X_hpi(h_pi_, X_delta):

        X_hpi = list()
        for i in range(len(X_delta)):
            mass = list()
            for j in range(len(h_pi_[0])):
                mass.append(X_delta[i] / h_pi_[i][j] ** 2)
            X_hpi.append(mass)
        return (X_hpi)

    def get_N_gd_(N_i_, h_pi_):
        mass = list()
        for i in range(len(N_i_)):
            N_gd_ = 0
            for j in range(len(h_pi_[0])):
                N_gd_ = N_gd_ + N_i_[i][j] / h_pi_[i][j]
            mass.append(N_gd_)
        return mass

    d = 0.075
    B = 0.034
    theta_p = 60
    H = 0.0175
    theta_p_ = 0.6
    z_p = 5
    delta = 0.00008
    h_p0 = 0.00008
    B_1 = 0.02
    B_2 = 0.01
    delta_1 = 0.00013
    delta_2 = 0.00013
    n = 9000
    delta_p = 0.146 * 10 ** 6
    t_0 = 40
    PRF = 1
    PRU = 0

    theta_p = theta_p * math.pi / 180
    theta_mp = (2 * math.pi / z_p) - theta_p
    m_0 = 1 - h_p0 / delta
    omega = math.pi * n / 30
    lamda = d * theta_p / B
    lamda_0 = B / d
    R = 0.5 * d
    KP1 = 2 - 0.5 * lamda
    KP2 = 1
    delta_t = [10, 20, 30]
    i = 0
    t_1 = list()
    t_k = list()
    for i in range(len(delta_t)):
        t_1.append(t_0 + delta_t[i])
        t_k.append(t_1[i] + 30)

    mu_1 = [0.019, 0.013, 0.00918]
    mu_k = [0.00672, 0.00507, 0.004]

    i = 0
    beta = list()
    for i in range(len(mu_k)):
        beta.append(ln(mu_1[i] / mu_k[i]) / (t_k[i] - t_1[i]))
    c_1 = [1950, 1998, 2029]
    p_1 = [870, 864, 858]

    i = 0
    X_delta = list()
    for i in range(len(c_1)):
        X_delta.append(beta[i] * mu_1[i] * omega * R ** 2 * theta_p / (c_1[i] * p_1[i] * delta ** 2))

    phi_p_i = get_phi_p_i()
    E_max = get_E_max(phi_p_i, m_0)

    E_pr = get_E_pr(phi_p_i, m_0, X_delta)
    E_pr_min = min(E_pr)
    E_max_min = min(E_max)
    E_d = min(E_pr_min, E_max_min)

    E_dm = 1.1

    E = 0.5

    h_pi_ = get_h_pi_(m_0, E, phi_p_i)
    X_hpi = get_X_hpi(h_pi_, X_delta)

    N_i_ = [[0.91, 1.045, 1.065, 1.045, 0.910], [0.982, 1.064, 1.076, 1.064, 0.982],
            [1.0248, 1.0756, 1.0831, 1.0756, 1.0248]]
    N_gd_ = get_N_gd_(N_i_, h_pi_)

    i = 0
    N_gd = list()
    Re_mp = list()
    N_mp = list()
    N_y = list()
    N_summ = list()
    Q = list()
    delta_t = list()
    for i in range(len(N_gd_)):
        N_gd.append(mu_1[i] * omega ** 2 * R ** 3 * theta_p * B * N_gd_[i] / delta)
        Re_mp.append(omega * R * H * p_1[i] / mu_1[i])
        N_mp.append(0.03 * mu_1[i] * omega ** 2 * R ** 3 * theta_mp * B * z_p * Re_mp[i] ** 0.75 / H)

        N_y.append(2 * math.pi * R ** 3 * omega ** 2 * mu_1[i] * (B_1 / delta_1 + B_2 / delta_2))
        N_summ.append(N_gd[i] + N_mp[i] + N_y[i])

        Q.append(math.pi * R * delta_p * (delta_1 ** 3 / B_1 + delta_2 ** 3 / B_2) * (1 + 1.5 * E ** 2) / (6 * mu_1[i]))

        delta_t.append(N_summ[i] / (c_1[i] * p_1[i] * Q[i]))

    delta_t_z = 17.7  # РИСУНОК 3.16
    t_1_z = t_0 + delta_t_z
    t_k = t_1_z + 30
    t_2 = t_1_z

    mu_1 = 0.0142
    mu_k = 0.0054
    c_1 = 1987
    p_1 = 865.4

    beta = 1 / (t_k - t_1_z) * ln(mu_1 / mu_k)
    X_delta = list()
    X_delta.append(beta * mu_1 * omega * R ** 2 * theta_p / (c_1 * p_1 * delta ** 2))

    X_hpi = get_X_hpi(h_pi_, X_delta)
    N_i_ = [0.968, 1.0604, 1.0737, 1.0604, 0.968]
    N_gd_ = 0
    i = 0
    for i in range(len(N_i_)):
        N_gd_ = N_gd_ + N_i_[i] / h_pi_[0][i]

    N_gd = mu_1 * omega ** 2 * R ** 3 * theta_p * B * N_gd_ / delta

    Re_mp = (omega * R * H * p_1 / mu_1)
    N_mp = (0.03 * mu_1 * omega ** 2 * R ** 3 * theta_mp * B * z_p * Re_mp ** 0.75 / H)

    N_y = 2 * math.pi * R ** 3 * omega ** 2 * mu_1 * (B_1 / delta_1 + B_2 / delta_2)

    N_summ = (N_gd + N_mp + N_y)
    Q = math.pi * R * delta_p * (delta_1 ** 3 / B_1 + delta_2 ** 3 / B_2) * (1 + 1.5 * E ** 2) / (6 * mu_1)

    delta_t_zz = 17.76  # НЕ ПОНЯЛ КАК РАСЧИТЫВАЕТСЯ

    P_i_ = [0.5292, 0.1458, 0.048, 0.1458, 0.5292]

    i = 0
    P_p_ = 0
    for i in range(len(P_i_)):
        P_p_ = P_p_ + KP1 * KP2 * P_i_[i] * cos(phi_p_i[0][i])

    P_p = mu_1 * omega * R ** 3 * theta_p ** 2 * B * P_p_ / delta ** 2
    t_max_ = 2.5972
    t_max = t_1_z + X_hpi[0][0] * t_max_ / beta
    m_1 = 1 - h_pi_[0][0]

    h_min_ = 0.3194
    h_min = h_min_ * delta

    E_1 = E - 0.02
    E_2 = E + 0.02

    h_p1i_ = get_h_pi_(m_0, E_1, phi_p_i)[0]
    P_1i_ = [0.5067, 0.148, 0.0528, 0.148, 0.5067]

    h_p2i_ = get_h_pi_(m_0, E_2, phi_p_i)[0]
    P_2i_ = [0.5632, 0.1437, 0.0432, 0.1437, 0.5632]

    KS_i = list()
    for i in range(z_p):
        KS_i.append(abs((P_2i_[i] - P_1i_[i]) / (h_p2i_[i] - h_p1i_[i])))

    KS = 0.5 * (KS_i[0] + KS_i[1] + KS_i[2] + KS_i[3] + KS_i[4])

    i = 0
    KSX = 0
    for i in range(z_p):
        KSX = KSX + KS_i[i] * cos(math.pi / 2 - phi_p_i[0][i]) ** 2

    i = 0
    KSY = 0
    for i in range(z_p):
        KSY = KSY + KS_i[i] * cos(0 - phi_p_i[0][i]) ** 2

    C = KS * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3
    C_x = KSX * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3
    C_y = KSY * mu_1 * omega * theta_p ** 2 * B * R ** 3 * KP1 * KP2 / delta ** 3

    t_max_i_ = [2.5972, 2.8928, 2.935, 2.8928, 2.5972]  # ИЗ ТАБЛИЦЫ 3.19

    t_max_i = list()
    i = 0
    for i in range(len(t_max_i_)):
        t_max_i.append(t_1_z + X_hpi[0][i] * t_max_i_[i] / beta)

    mu_max_i = [0.00896, 0.0124, 0.013, 0.0124, 0.00896]
    mu_avg_i = list()
    KD_i = list()
    i = 0
    for i in range(len(mu_max_i)):
        mu_avg_i.append(0.5 * (mu_1 + mu_max_i[i]))
        KD_i.append(mu_avg_i[i] / (h_pi_[0][i]) ** 3)

    KD = 0.5 * (KD_i[0] + KD_i[1] + KD_i[2] + KD_i[3] + KD_i[4])

    i = 0
    KDX = 0
    KDY = 0
    for i in range(z_p):
        KDX = KDX + KD_i[i] * cos(math.pi / 2 - phi_p_i[0][i]) ** 2
        KDY = KDY + KD_i[i] * cos(0 - phi_p_i[0][i]) ** 2

    K = KD * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3

    K_x = KDX * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3
    K_y = KDY * B * R ** 3 * theta_p ** 3 * (1 - 0.315 * lamda * th(math.pi / lamda)) / delta ** 3



    def packer(self):
        self.calc_x()














