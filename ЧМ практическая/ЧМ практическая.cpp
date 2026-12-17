#include <Windows.h>
#include <iostream>
#include <cmath>

// Таблица разделённых разностей
void DividedDiff(double t[], double v[], int n, double tab[][4])
{
    for (int i = 0; i < n; i++)
    {
        tab[i][0] = v[i];
    }

    for (int j = 1; j < n; j++)
    {
        for (int i = 0; i < n - j; i++)
        {
            tab[i][j] = (tab[i + 1][j - 1] - tab[i][j - 1]) / (t[i + j] - t[i]);
        }
    }
}

// Вычисление многочлена Ньютона в точке x
double NewtonEval(double t[], double tab[][4], int n, double x)
{
    double result = tab[0][0];
    double prod = 1.0;

    for (int k = 1; k < n; k++)
    {
        prod *= (x - t[k - 1]);
        result += tab[0][k] * prod;
    }

    return result;
}

// Функция скорости
double vFunc(double x)
{
    return -x * x * x - 6.0 * x * x + 22.0 * x + 10.0;
}

// Метод бисекции
double Bisection(double a, double b, double eps, double& errOut)
{
    double fa = vFunc(a);

    while ((b - a) / 2.0 > eps)
    {
        double c = (a + b) / 2.0;
        double fc = vFunc(c);

        if (fa * fc < 0.0)
        {
            b = c;
        }
        else
        {
            a = c;
            fa = fc;
        }
    }

    errOut = (b - a) / 2.0;
    return (a + b) / 2.0;
}

// Метод трапеций
double Trapezoid(double a, double b, int n)
{
    double h = (b - a) / n;
    double s = 0.5 * (vFunc(a) + vFunc(b));

    for (int i = 1; i < n; i++)
    {
        s += vFunc(a + i * h);
    }

    return s * h;
}

int main()
{
    SetConsoleCP(1251);
    SetConsoleOutputCP(1251);

    std::cout << "Задание 1. Восстановление функции скорости\n";

    double t[4] = { 0, 1, 2, 3 };
    double v[4] = { 10, 25, 22, -5 };
    double tab[4][4]{};

    DividedDiff(t, v, 4, tab);

    std::cout << "\tКоэффициенты Ньютона: ";
    for (int i = 0; i < 4; i++)
    {
        std::cout << tab[0][i] << " ";
    }
    std::cout << "\n";

    double x = 1.5;
    double value = NewtonEval(t, tab, 4, x);
    std::cout << "\tN(1.5) = " << value << " м/с\n\n";

    std::cout << "Задание 2. Поиск момента апекса (скорость = 0)\n";

    double err2 = 0.0;
    double root = Bisection(2.0, 3.0, 1e-6, err2);

    std::cout << "\tКорень t = " << root << " секунд\n";
    std::cout << "\tПогрешность = " << err2 << " секунд\n\n";

    std::cout << "Задание 3. Вычисление пройденного пути за первые 2 секунды\n";

    double S2 = Trapezoid(0.0, 2.0, 2);
    double S4 = Trapezoid(0.0, 2.0, 4);

    double S = (4.0 * S4 - S2) / 3.0;
    double e = fabs(S4 - S2) / 3.0;

    std::cout << "\tS(n=2) = " << S2 << " м\n";
    std::cout << "\tS(n=4) = " << S4 << " м\n";
    std::cout << "\tУточнённое S = " << S << " м\n";
    std::cout << "\tПогрешность = " << e << " м\n";

    return 0;
}