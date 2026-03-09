FROM gcc:latest

WORKDIR /app
COPY pricer.cpp .

RUN g++ -O2 -o pricer pricer.cpp -lm

EXPOSE 8765

CMD ["./pricer"]