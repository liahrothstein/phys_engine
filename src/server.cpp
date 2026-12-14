// phys_engine: встроенный HTTP-сервер интерактивного UI (см. server.hpp).
// Сокеты BSD/Winsock2 без внешних зависимостей: один поток, соединения по
// очереди — для локальной работы одного пользователя этого достаточно.
#include "phys/server.hpp"
#include "phys/exporter.hpp"
#include "phys/json.hpp"
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

// --- Портабельный сетевой слой: Winsock2 (Windows) vs POSIX (остальное) ---
#if defined(_WIN32)
#include <winsock2.h>
#include <ws2tcpip.h>
using SocketT = SOCKET;
constexpr SocketT kBadSocket = INVALID_SOCKET;
#define PHYS_SOCK_ERROR SOCKET_ERROR
#else
#include <arpa/inet.h>
#include <cerrno>
#include <csignal>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>
using SocketT = int;
constexpr SocketT kBadSocket = -1;
#define PHYS_SOCK_ERROR (-1)
#endif

namespace phys::server {

namespace {

// Сравнение без учёта регистра (strncasecmp отсутствует на MSVC).
bool ieqN(const char* a, const char* b, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        const int ca = static_cast<unsigned char>(a[i]);
        const int cb = static_cast<unsigned char>(b[i]);
        if (std::tolower(ca) != std::tolower(cb)) return false;
        if (!ca) return true; // обе строки кончились одновременно
    }
    return true;
}

#if defined(_WIN32)
// RAII-обёртка WSAStartup/WSACleanup: один вызов на процесс.
struct WsaInit {
    bool ok = false;
    WsaInit() {
        WSADATA data;
        ok = WSAStartup(MAKEWORD(2, 2), &data) == 0;
        if (!ok) std::fprintf(stderr, "serve: WSAStartup failed\n");
    }
    ~WsaInit() { if (ok) WSACleanup(); }
};
void closeSocket(SocketT s) { ::closesocket(s); }
#else
void closeSocket(SocketT s) { ::close(s); }
#endif

// send без SIGPIPE: на Linux — MSG_NOSIGNAL, на Windows SIGPIPE нет вовсе.
int sendAll(SocketT fd, const char* data, size_t len) {
#if defined(_WIN32)
    return ::send(fd, data, static_cast<int>(len), 0);
#else
    return ::send(fd, data, len, MSG_NOSIGNAL);
#endif
}

// Читаем запрос: заголовки до \r\n\r\n, затем Content-Length байт тела.
bool readRequest(SocketT fd, std::string& method, std::string& path,
                 std::string& body) {
    std::string req;
    char buf[4096];

    size_t hdr = std::string::npos;
    while (hdr == std::string::npos) {
        const int n = ::recv(fd, buf, sizeof(buf), 0);
        if (n <= 0) return false;
        req.append(buf, static_cast<size_t>(n));
        hdr = req.find("\r\n\r\n");
    }
    // Первая строка: METHOD PATH HTTP/x
    const size_t sp1 = req.find(' ');
    if (sp1 == std::string::npos) return false;
    method = req.substr(0, sp1);
    const size_t sp2 = req.find(' ', sp1 + 1);
    if (sp2 == std::string::npos) return false;
    path = req.substr(sp1 + 1, sp2 - sp1 - 1);

    // Content-Length из заголовков (без учёта регистра).
    size_t contentLen = 0;
    const std::string headers = req.substr(0, hdr);
    size_t pos = 0;
    while ((pos = headers.find("\r\n", pos)) != std::string::npos) {
        const size_t lineStart = pos + 2;
        const size_t lineEnd = headers.find("\r\n", lineStart);
        const std::string line =
            headers.substr(lineStart, lineEnd == std::string::npos
                                          ? std::string::npos
                                          : lineEnd - lineStart);
        if (line.size() > 15 && ieqN(line.c_str(), "Content-Length:", 15))
            contentLen = static_cast<size_t>(std::atoll(line.c_str() + 15));
        pos = lineEnd;
    }

    // Тело: что уже прочитано + досылаем недостающее.
    body = req.substr(std::min(hdr + 4, req.size()));
    while (body.size() < contentLen) {
        const int n = ::recv(fd, buf, sizeof(buf), 0);
        if (n <= 0) break;
        body.append(buf, static_cast<size_t>(n));
    }
    return true;
}

bool writeAll(SocketT fd, const std::string& data) {
    size_t sent = 0;
    while (sent < data.size()) {
        const int n = sendAll(fd, data.data() + sent, data.size() - sent);
        if (n <= 0) return false;
        sent += static_cast<size_t>(n);
    }
    return true;
}

void respond(SocketT fd, const char* status, const char* type, const std::string& body) {
    char head[256];
    std::snprintf(head, sizeof(head),
                  "HTTP/1.1 %s\r\nContent-Type: %s\r\nContent-Length: %zu\r\n"
                  "Cache-Control: no-store\r\nConnection: close\r\n\r\n",
                  status, type, body.size());
    std::string resp(head);
    resp += body;
    writeAll(fd, resp);
}

void printSockError(const char* what) {
#if defined(_WIN32)
    std::fprintf(stderr, "serve: %s failed: WSA error %d\n", what, WSAGetLastError());
#else
    std::perror(what);
#endif
}

} // namespace

int run(int port, const std::string& html) {
#if defined(_WIN32)
    const WsaInit wsa;
    if (!wsa.ok) return 1;
#else
    // Отвалившиеся соединения не должны ронять процесс SIGPIPE.
    ::signal(SIGPIPE, SIG_IGN);
#endif

    SocketT sock = ::socket(AF_INET, SOCK_STREAM, 0);
    if (sock == kBadSocket) {
        printSockError("socket");
        return 1;
    }
    // SO_REUSEADDR: и POSIX, и Winsock ждут 4-байтовый int (BOOL), а не char.
    // Без него перезапуск сервера падает на bind, пока живы TIME_WAIT-сокеты.
    int one = 1;
    if (::setsockopt(sock, SOL_SOCKET, SO_REUSEADDR,
                     reinterpret_cast<const char*>(&one), sizeof(one)) == PHYS_SOCK_ERROR)
        printSockError("setsockopt(SO_REUSEADDR)"); // не фатально — попробуем bind

    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK); // только локально
    addr.sin_port = htons(static_cast<uint16_t>(port));
    if (::bind(sock, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) == PHYS_SOCK_ERROR) {
        printSockError("bind");
        closeSocket(sock);
        return 1;
    }
    if (::listen(sock, 8) == PHYS_SOCK_ERROR) {
        printSockError("listen");
        closeSocket(sock);
        return 1;
    }

    // Фактический порт (при port=0 система выделяет свободный).
    sockaddr_in actual{};
    socklen_t len = sizeof(actual);
    ::getsockname(sock, reinterpret_cast<sockaddr*>(&actual), &len);
    const int actualPort = ntohs(actual.sin_port);

    std::printf("phys_engine serve: интерактивный UI → http://127.0.0.1:%d\n"
                "(Ctrl+C — остановить)\n",
                actualPort);
    std::fflush(stdout);

    while (true) {
        const SocketT fd = ::accept(sock, nullptr, nullptr);
        if (fd == kBadSocket) {
#if defined(_WIN32)
            printSockError("accept");
            break;
#else
            if (errno == EINTR) continue;
            printSockError("accept");
            break;
#endif
        }

        std::string method, path, body;
        if (readRequest(fd, method, path, body)) {
            if (method == "GET" && (path == "/" || path == "/index.html")) {
                respond(fd, "200 OK", "text/html; charset=utf-8", html);
            } else if (method == "GET" && path == "/health") {
                respond(fd, "200 OK", "application/json", "{\"status\":\"ok\"}");
            } else if (method == "POST" && path == "/simulate") {
                // {"scene": "qn_bohr", "p.<параметр>": 3.0, ...}
                std::map<std::string, json::Value> req;
                std::string sceneId;
                std::map<std::string, double> params;

                if (json::parseObject(body, req)) {
                    if (auto* s = std::get_if<std::string>(&req["scene"]))
                        sceneId = *s;
                    // Мини-парсер берёт только плоские объекты, поэтому UI
                    // шлёт параметры на верхнем уровне с префиксом "p.".
                    for (const auto& [k, v] : req)
                        if (k.rfind("p.", 0) == 0)
                            params[k.substr(2)] = json::asNumber(v);
                }

                World world;
                scenes::SceneMeta meta;
                if (!sceneId.empty() &&
                    scenes::buildScene(sceneId, params, world, meta)) {
                    const std::string json = exportSceneJson(meta, world);
                    respond(fd, "200 OK", "application/json", json);
                } else {
                    respond(fd, "400 Bad Request", "application/json",
                            "{\"error\": \"неизвестная сцена\"}");
                }
            } else {
                respond(fd, "404 Not Found", "text/plain; charset=utf-8",
                        "не найдено");
            }
        }
        closeSocket(fd);
    }
    closeSocket(sock);
    return 0;
}

} // namespace phys::server
