#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <iomanip>
#include "AtspGraph.h"
#include "GeneticAlgorithm.h"

std::map<std::string, int> optimalValues = {
    {"br17.atsp", 39}, {"ftv33.atsp", 1286}, {"ftv38.atsp", 1530},
    {"p43.atsp", 5620}, {"ry48p.atsp", 14422}, {"ftv55.atsp", 1608},
    {"ftv70.atsp", 1950}, {"kro124p.atsp", 36230}, {"ftv170.atsp", 2755},
    {"rbg323.atsp", 1326}, {"rbg403.atsp", 2465}
};

double calculateError(long long found, int optimal) {
    return ((double)(found - optimal) / optimal) * 100.0;
}


void runGridSearch() {
    std::string targetFile = "ftv170.atsp";
    AtspGraph g;
    if (!g.loadFromFile(targetFile)) {
        std::cout << "[BLAD] Nie mozna wczytac pliku " << targetFile << "! Skopiuj go do folderu.\n";
        return;
    }


    std::vector<int> popSizes = {100, 200};
    std::vector<double> mutRates = {0.05, 0.15, 0.25};
    std::vector<double> crossRates = {0.70, 0.85};

    double limit = 60.0;
    int opt = optimalValues[targetFile];

    std::ofstream out("wyniki_5_5_gridsearch.csv");
    out << "Plik;PopSize;MutRate;CrossRate;KosztZnaleziony;Blad(%);CzasZnalezienia(s)\n";

    std::cout << "\n>>> START GRID SEARCH DLA " << targetFile << " <<<\n";
    std::cout << "Testowanych kombinacji: " << (popSizes.size() * mutRates.size() * crossRates.size()) << "\n";
    std::cout << "Szacowany czas: " << (popSizes.size() * mutRates.size() * crossRates.size()) << " minut.\n\n";

    double bestError = 999999.0;
    std::string bestParams = "";

    for (int pop : popSizes) {
        for (double pm : mutRates) {
            for (double pc : crossRates) {
                std::cout << "Test: Pop=" << pop << ", Pm=" << pm << ", Pc=" << pc << " ... " << std::flush;

                GeneticAlgorithm ga(g);
                ga.setParameters(limit, pop, pm, pc, 2, 1, 1);

                GeneticResult res = ga.solve();
                double err = calculateError(res.bestCost, opt);

                out << targetFile << ";" << pop << ";" << pm << ";" << pc << ";"
                    << res.bestCost << ";" << err << ";" << res.timeToFindBest << "\n";

                std::cout << "Zakonczono! Blad: " << err << "%\n";

                if (err < bestError) {
                    bestError = err;
                    bestParams = "Pop=" + std::to_string(pop) + ", Pm=" + std::to_string(pm) + ", Pc=" + std::to_string(pc);
                }
            }
        }
    }
    out.close();
    std::cout << "\n>>> ZAKONCZONO TUNING! <<<\n";
    std::cout << "Najlepsze parametry: " << bestParams << " (Blad: " << bestError << "%)\n";
    std::cout << "Dane zapisano do pliku 'wyniki_5_5_gridsearch.csv'\n";
}

void runAutomatedTests() {
    std::vector<std::string> allFiles = {
        "br17.atsp", "ftv33.atsp", "ftv38.atsp", "p43.atsp", "ry48p.atsp",
        "ftv55.atsp", "ftv70.atsp", "kro124p.atsp", "rbg323.atsp", "rbg403.atsp", "ftv170.atsp"
    };

    double limitOthers = 60.0;
    double limitRozmiar = 900.0;

    std::cout << "\n>>> START AUTOMATYCZNYCH BADAN <<<\n";

    std::cout << "[1/5] Test 3.0: Zaleznosc czasu/bledu od rozmiaru (LIMIT = 15min)...\n";
    std::ofstream out1("wyniki_3_0_rozmiar.csv");
    out1 << "Plik;N;Optimum;KosztZnaleziony;SredniaPop;Blad(%);CzasZnalezieniaRekordu(s)\n";
    for (const auto& file : allFiles) {
        AtspGraph g; if (!g.loadFromFile(file)) continue;
        GeneticAlgorithm ga(g);
        ga.setParameters(limitRozmiar, 100, 0.05, 0.8, 1, 1, 2);
        std::cout << " -> " << file << "... " << std::flush;
        GeneticResult res = ga.solve();
        int opt = optimalValues[file];
        out1 << file << ";" << g.getDimension() << ";" << opt << ";" << res.bestCost << ";"
             << res.averageLastPopulationCost << ";" << calculateError(res.bestCost, opt) << ";" << res.timeToFindBest << "\n";
        std::cout << "OK (" << calculateError(res.bestCost, opt) << "%)\n";
    }
    out1.close();

    std::cout << "\n[2/5] Test 3.5: Wplyw rozmiaru populacji...\n";
    std::ofstream out2("wyniki_3_5_populacja.csv");
    out2 << "Plik;RozmiarPopulacji;KosztZnaleziony;Blad(%);CzasZnalezieniaRekordu(s)\n";
    std::vector<int> popSizes = {10, 50, 100, 200};
    for (const auto& file : allFiles) {
        AtspGraph g; if (!g.loadFromFile(file)) continue;
        int opt = optimalValues[file];
        for (int pop : popSizes) {
            GeneticAlgorithm ga(g);
            ga.setParameters(limitOthers, pop, 0.05, 0.8, 1, 1, 2);
            GeneticResult res = ga.solve();
            out2 << file << ";" << pop << ";" << res.bestCost << ";" << calculateError(res.bestCost, opt) << ";" << res.timeToFindBest << "\n";
        }
        std::cout << " -> " << file << " ukonczono.\n";
    }
    out2.close();


    std::cout << "\n[3/5] Test 4.0: Wplyw metody mutacji...\n";
    std::ofstream out3("wyniki_4_0_mutacja.csv");
    out3 << "Plik;MetodaMutacji;KosztZnaleziony;Blad(%);CzasZnalezieniaRekordu(s)\n";
    for (const auto& file : allFiles) {
        AtspGraph g; if (!g.loadFromFile(file)) continue;
        int opt = optimalValues[file];
        for (int mut = 1; mut <= 2; ++mut) {
            GeneticAlgorithm ga(g);
            ga.setParameters(limitOthers, 100, 0.05, 0.8, 1, 1, mut);
            GeneticResult res = ga.solve();
            out3 << file << ";" << (mut==1 ? "Swap" : "Inwersja") << ";" << res.bestCost << ";" << calculateError(res.bestCost, opt) << ";" << res.timeToFindBest << "\n";
        }
    }
    out3.close();

    std::cout << "\n[4/5] Test 4.5: Wplyw metody krzyzowania...\n";
    std::ofstream out4("wyniki_4_5_krzyzowanie.csv");
    out4 << "Plik;MetodaKrzyzowania;KosztZnaleziony;Blad(%);CzasZnalezieniaRekordu(s)\n";
    for (const auto& file : allFiles) {
        AtspGraph g; if (!g.loadFromFile(file)) continue;
        int opt = optimalValues[file];
        for (int cross = 1; cross <= 2; ++cross) {
            GeneticAlgorithm ga(g);
            ga.setParameters(limitOthers, 100, 0.05, 0.8, 1, cross, 2);
            GeneticResult res = ga.solve();
            out4 << file << ";" << (cross==1 ? "OX" : "PMX") << ";" << res.bestCost << ";" << calculateError(res.bestCost, opt) << ";" << res.timeToFindBest << "\n";
        }
    }
    out4.close();

    std::cout << "\n[5/5] Test 5.0: Wplyw metody selekcji...\n";
    std::ofstream out5("wyniki_5_0_selekcja.csv");
    out5 << "Plik;MetodaSelekcji;KosztZnaleziony;Blad(%);CzasZnalezieniaRekordu(s)\n";
    for (const auto& file : allFiles) {
        AtspGraph g; if (!g.loadFromFile(file)) continue;
        int opt = optimalValues[file];
        for (int sel = 1; sel <= 2; ++sel) {
            GeneticAlgorithm ga(g);
            ga.setParameters(limitOthers, 100, 0.05, 0.8, sel, 1, 2);
            GeneticResult res = ga.solve();
            out5 << file << ";" << (sel==1 ? "Turniej" : "Ruletka") << ";" << res.bestCost << ";" << calculateError(res.bestCost, opt) << ";" << res.timeToFindBest << "\n";
        }
    }
    out5.close();

    std::cout << "\n>>> ZAKONCZONO POMYSLNIE! Wszystkie pliki .csv wygenerowane. <<<\n";
}

int main() {
    AtspGraph graph;
    GeneticAlgorithm* ga = nullptr;

    double timeLimit = 60.0;
    int populationSize = 100;
    double mutationRate = 0.05;
    double crossoverRate = 0.80;

    int selectionMethod = 1;
    int crossoverMethod = 1;
    int mutationMethod = 2;

    std::string currentFile = "";

    int choice;
    do {
        std::cout << "\n=== ALGORYTM GENETYCZNY (TSP/ATSP) ===\n";
        std::cout << "1. Wczytanie danych z pliku (obecnie: " << (currentFile.empty() ? "brak" : currentFile) << ")\n";
        std::cout << "2. Kryterium stopu [czas w sek.] (obecnie: " << timeLimit << " s)\n";
        std::cout << "3. Wielkosc populacji poczatkowej (obecnie: " << populationSize << ")\n";
        std::cout << "4. Wspolczynnik mutacji (obecnie: " << mutationRate << ")\n";
        std::cout << "5. Wspolczynnik krzyzowania (obecnie: " << crossoverRate << ")\n";
        std::cout << "6. Wybor metody krzyzowania (obecnie: " << (crossoverMethod == 1 ? "OX" : "PMX") << ")\n";
        std::cout << "7. Wybor metody mutacji (obecnie: " << (mutationMethod == 1 ? "Swap" : "Inwersja") << ")\n";
        std::cout << "8. Wybor metody selekcji (obecnie: " << (selectionMethod == 1 ? "Turniej" : "Ruletka") << ")\n";
        std::cout << "9. URUCHOM ALGORYTM\n";
        std::cout << "10. AUTO-TESTY (Generowanie plikow do sprawozdania)\n";
        std::cout << "0. Wyjscie\n";
        std::cout << "Wybor: ";
        std::cin >> choice;

        switch (choice) {
            case 1: {
                std::cout << "Podaj nazwe pliku (np. ftv47.atsp): ";
                std::cin >> currentFile;
                if (graph.loadFromFile(currentFile)) {
                    std::cout << "Wczytano pomyslnie. Rozmiar: " << graph.getDimension() << "\n";
                    if (ga) delete ga;
                    ga = new GeneticAlgorithm(graph);
                } else {
                    currentFile = "";
                }
                break;
            }
            case 2: std::cout << "Podaj czas [s]: "; std::cin >> timeLimit; break;
            case 3: std::cout << "Podaj wielkosc populacji: "; std::cin >> populationSize; break;
            case 4: std::cout << "Podaj wspolczynnik mutacji (0.0 - 1.0): "; std::cin >> mutationRate; break;
            case 5: std::cout << "Podaj wspolczynnik krzyzowania (0.0 - 1.0): "; std::cin >> crossoverRate; break;
            case 6: std::cout << "Metoda krzyzowania (1-OX, 2-PMX): "; std::cin >> crossoverMethod; break;
            case 7: std::cout << "Metoda mutacji (1-Swap, 2-Inwersja): "; std::cin >> mutationMethod; break;
            case 8: std::cout << "Metoda selekcji (1-Turniej, 2-Ruletka): "; std::cin >> selectionMethod; break;
            case 9: {
                if (!graph.isLoaded() || !ga) {
                    std::cout << "Brak danych! Najpierw wczytaj plik (Opcja 1).\n";
                    break;
                }
                ga->setParameters(timeLimit, populationSize, mutationRate, crossoverRate,
                                  selectionMethod, crossoverMethod, mutationMethod);

                std::cout << "\nTrwa ewolucja (" << timeLimit << " s)...\n";
                GeneticResult result = ga->solve();

                int optimum = optimalValues.count(currentFile) ? optimalValues[currentFile] : -1;

                std::cout << "\n=== WYNIKI ===\n";
                std::cout << "Najlepsze znalezione rozwiazanie: " << result.bestCost << "\n";
                std::cout << "Czas znalezienia najlepszego (s): " << result.timeToFindBest << "\n";
                std::cout << "Srednia dlugosc w ostatniej populacji: " << result.averageLastPopulationCost << "\n";

                if (optimum != -1) {
                    double errBest = calculateError(result.bestCost, optimum);
                    double errAvg = calculateError(result.averageLastPopulationCost, optimum);
                    std::cout << "Optimum dla " << currentFile << ": " << optimum << "\n";
                    std::cout << "Blad (najlepsze): " << errBest << " %\n";
                    std::cout << "Blad (srednia ost. pop.): " << errAvg << " %\n";
                }
                break;
            }
            case 10: runAutomatedTests(); break;
            case 11: runGridSearch(); break;
        }
    } while (choice != 0);

    if (ga) delete ga;
    return 0;
}