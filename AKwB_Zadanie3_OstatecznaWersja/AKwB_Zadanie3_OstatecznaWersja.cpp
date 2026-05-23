#include <algorithm>
#include <iostream>
#include <sstream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>

using namespace std;

class Sequence {
public:
    int id = 0;
    string header;
    string originalSeq;
    vector<int> quality;
    string editedSeq;
    vector<int> mappingSeqID;
};

class Vertex {
public:
    int id = 0;
    int seqId = 0;
    int startPosition = 0;
    string k_mer;
    vector<int> NeighborsID;
};

vector<Sequence> sequences;
vector<Vertex> vertices;

bool ReadInstance(string fastaName, string qualName) {

    ifstream fastaFile(fastaName);
    if (!fastaFile) return false;

    int idCounter = 0;
    bool first = true;
    string line;

    Sequence currentSeq;

    while (getline(fastaFile, line)) {

        if (line.empty()) continue;

        if (line.back() == '\r') line.pop_back();

        if (line[0] == '>') {

            if (!first) {
                sequences.push_back(currentSeq);
                currentSeq = Sequence();
            }

            currentSeq.id = idCounter++;
            currentSeq.header = line.substr(1);
            first = false;

        }
        else {
            currentSeq.originalSeq += line;
        }
    }

    sequences.push_back(currentSeq);

    ifstream qualFile(qualName);
    if (!qualFile) return false;

    int currentSeqID = -1;

    while (getline(qualFile, line)) {

        if (line.empty()) continue;

        if (line[0] == '>') {
            currentSeqID++;
        }
        else {
            stringstream ss(line);
            int qualityValue;

            while (ss >> qualityValue) {
                sequences[currentSeqID].quality.push_back(qualityValue);
            }
        }
    }

    cout << "\nWczytano " << sequences.size() << " sekwencji.";

    return true;
}

void RemoveNucleotides(int reliability) {

    for (int i = 0; i < sequences.size(); i++) {

        int totalNucleotides = sequences[i].quality.size();
        int keptNucleotides = 0;

        for (int j = 0; j < sequences[i].quality.size(); j++) {

            if (sequences[i].quality[j] >= reliability) {

                sequences[i].editedSeq += sequences[i].originalSeq[j];
                sequences[i].mappingSeqID.push_back(j + 1);
                keptNucleotides++;
            }
        }
        int procent = 0;
        int removed = totalNucleotides - keptNucleotides;

        if (totalNucleotides > 0) {
            procent = (removed * 100) / totalNucleotides;
        }

        cout << "\n\nSekwencja " << i + 1 << " (" << sequences[i].header << "):";
        cout << "\nUsunieto " << removed << " nukleotydow" << " (" << procent << "%)";

    }
}

bool CreateVertices(int k_lenght) {

    int vertexCounter = 0;

    for (int i = 0; i < sequences.size(); i++) {

        if (sequences[i].editedSeq.length() < k_lenght) {
            cout << "\nNie udalo sie utworzyc grafu.";
            cout << "\nSekwencja nr " << i + 1 << " jest za krotka.";
            cout << "\nZmniejsz prog wiarygodnosci i sprobuj ponownie...";
            return false;
        }

        for (int j = 0; j <= sequences[i].editedSeq.length() - k_lenght; j++) {

            Vertex v;
            v.id = vertexCounter++;
            v.seqId = i;
            v.k_mer = sequences[i].editedSeq.substr(j, k_lenght);
            v.startPosition = sequences[i].mappingSeqID[j];
            vertices.push_back(v);
        }
    }

    cout << "\n\nUtworzono " << vertices.size() << " wierzcholkow.";
    return true;
}

void ConnectVertices(int k_length) {

    int edgesCount = 0;

    for (int i = 0; i < vertices.size(); i++) {
        for (int j = i + 1; j < vertices.size(); j++) {

            if (vertices[i].seqId == vertices[j].seqId) continue;

            int distance = abs(vertices[i].startPosition - vertices[j].startPosition);
            if (distance >= (10 * k_length)) continue;

            if (vertices[i].k_mer == vertices[j].k_mer) {
                vertices[i].NeighborsID.push_back(vertices[j].id);
                vertices[j].NeighborsID.push_back(vertices[i].id);
                edgesCount++;
            }
        }
    }

    cout << "\n\nUtworzono " << edgesCount << " krawedzi." << endl;
}

bool CompareVertices(Vertex a, Vertex b) {
    if (a.NeighborsID.size() > b.NeighborsID.size()) {
        return true;
    }
    else {
        return false;
    }
}

void FindStar() {

    vector<Vertex> sortedVertices = vertices;
    sort(sortedVertices.begin(), sortedVertices.end(), CompareVertices);

    vector<int> bestStar;

    for (int i = 0; i < sortedVertices.size(); i++) {

        Vertex center = sortedVertices[i];

        if (center.NeighborsID.size() < sequences.size() - 1) continue;

        vector<int> currentStar;
        currentStar.push_back(center.id);

        vector<bool> usedSequences(sequences.size(), false);
        usedSequences[center.seqId] = true;

        for (int j = 0; j < center.NeighborsID.size(); j++) {

            Vertex neighbor = vertices[center.NeighborsID[j]];

            if (!usedSequences[neighbor.seqId]) {
                currentStar.push_back(neighbor.id);
                usedSequences[neighbor.seqId] = true;
            }
        }

        if (currentStar.size() == sequences.size()) {
            bestStar = currentStar;
            break;
        }
    }

    if (bestStar.size() == sequences.size()) {

        cout << "\nNr sekwencji  Nr pozycji  Sekwencja nukleotydowa" << endl;

        for (int i = 0; i < bestStar.size(); i++) {

            Vertex v = vertices[bestStar[i]];
            cout << v.seqId + 1 << "\t\t";
            cout << v.startPosition << "\t\t";
            cout << v.k_mer << endl;
        }

    }
    else {
        cout << "\nNie znaleziono motywu dla podanych parametrow.";
    }
}

void menu() {

    string fastaName, qualName;
    cout << "Podaj nazwe pliku .fasta: ";
    cin >> fastaName;
    cout << "Podaj nazwe pliku .qual: ";
    cin >> qualName;

    if (!ReadInstance(fastaName, qualName)) {
        cout << "\nNie udalo sie wczytac instancji.";
        return;
    }

    int reliability = 0;
    int k_lenght = 0;
    cout << "\n\nPodaj prog wiarygodnosci: ";
    cin >> reliability;
    cout << "Podaj dlugosc podciagu (4-9): ";
    cin >> k_lenght;

    while (k_lenght < 4 || k_lenght > 9) {
        cout << "Podaj dlugosc podciagu (4-9): ";
        cin >> k_lenght;
    }

    RemoveNucleotides(reliability);

    if (CreateVertices(k_lenght)) {

        ConnectVertices(k_lenght);

        FindStar();

    }

}

int main() {

    system("color f0");

    menu();

    return 0;

}